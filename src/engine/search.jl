# Searching sequence databases, on several threads.

const Database = Union{Vector{Sequence}, SequenceReader}

# A database is divided into blocks: ranges of a vector, or of the bytes of a FASTA file,
# which each thread then parses for itself.
const BLOCK_SIZE = 2^17 # residues or bytes, roughly

blocks(seqs::Vector{Sequence}) = blocks_of(length(seqs), cumsum(length.(seqs)))
function blocks_of(n::Int, cumulative::Vector{Int}, block_size::Int = BLOCK_SIZE)
    out = UnitRange{Int}[]
    from, done = 1, 0
    for i in 1:n
        if i == n || cumulative[i] - done >= block_size
            push!(out, from:i)
            from, done = i + 1, cumulative[i]
        end
    end
    return out
end

function blocks(r::SequenceReader)
    data = r.lines.data
    out = UnitRange{Int}[]
    from = r.lines.pos
    while from <= length(data)
        next = findnext(codeunits("\n>"), data, min(from + BLOCK_SIZE, length(data)))
        to = isnothing(next) ? length(data) : first(next)
        push!(out, from:to)
        from = to + 1
    end
    return out
end

function each_sequence(f, seqs::Vector{Sequence}, block, abc::Alphabet)
    for i in block
        f(digitized(seqs[i], abc))
    end
    return
end
function each_sequence(f, r::SequenceReader, block, abc::Alphabet)
    r = SequenceReader(LineReader(r.lines.data, first(block)), r.source, r.format, abc, r.inmap, nothing, nothing, 0)
    while r.lines.pos <= last(block)
        sq = read_next(r)
        isnothing(sq) && break
        f(sq)
    end
    return
end
function digitized(sq::Sequence, abc::Alphabet)
    sq.abc === abc && return sq
    isnothing(sq.abc) || fail("sequence ", sq.name, " and the model have different alphabets")
    return Sequence(sq.name, digitize(abc, sq.residues, sq.name), abc; sq.acc, sq.desc, sq.ss, sq.taxid)
end

"A file to open when the alphabet of the models is known. `format` can be `nothing`, to detect it."
struct SequenceFile
    input::Input
    format::Union{String, Symbol, Nothing}
end

"Open a sequence file to search. FASTA files are parsed as they are searched."
open_database(path::Input, abc::Alphabet) = open_database(SequenceFile(path, nothing), abc)
open_database(f::SequenceFile, abc::Alphabet) = open_database(SequenceReader(f.input; f.format, abc), abc)
open_database(r::SequenceReader, abc::Alphabet) = r.format === :fasta && r.abc === abc ? r : collect(r)
open_database(sequences::Vector{Sequence}, ::Alphabet) = sequences
open_database(sequences, ::Alphabet) = collect(Sequence, sequences)

"""
A sequence, and the model made from it to search for its relatives. In an iterative search,
`previous` has the names of the targets that were included in the round before.
"""
struct SequenceQuery
    sequence::Sequence
    hmm::ProfileHMM
    previous::Union{Set{String}, Nothing}
end
model(hmm::ProfileHMM) = hmm
model(q::SequenceQuery) = q.hmm

const SCORE_SYSTEM_OPTIONS = (:popen, :pextend, :mx, :mxfile)
const CALIBRATION_OPTIONS = (:seed, :EmL, :EmN, :EvL, :EvN, :EfL, :EfN, :Eft)

"Split keyword arguments into those called `names` and the others."
function take_options(kws, names)
    all = (; kws...)
    return pairs(NamedTuple{filter(in(names), keys(all))}(all)), pairs(NamedTuple{filter(!in(names), keys(all))}(all))
end

"Make queries from sequences as they are needed, several at a time. `calibration` is that of [`BuildOptions`](@ref)."
function sequence_queries(sequences, system::ScoreSystem, calibration, threads::Integer)
    return Iterators.flatten(
        Iterators.map(Iterators.partition(sequences, 64)) do batch
            parallel_map(batch, threads) do sq
                SequenceQuery(digitized(sq, system.abc), build(sq, system; calibration...), nothing)
            end
        end
    )
end

"The alphabet of queries. Text is taken as protein, and so are the queries of other iterators, which can't be looked at in advance."
query_alphabet(sequences::AbstractVector{Sequence}) = isempty(sequences) ? AMINO : something(first(sequences).abc, AMINO)
query_alphabet(r::SequenceReader) = something(r.abc, AMINO)
query_alphabet(_) = AMINO

"What one thread found in one block for one query."
struct BlockResult
    block::Int
    hits::Vector{Hit}
    counts::SearchCounts
    seconds::Float64
end

"""
    search(hmm, sequences; threads=Threads.nthreads(), options...)

Search `sequences` for matches to a profile HMM, as `hmmsearch` does. Returns a
[`SearchResult`](@ref): a vector of the [`Hit`](@ref)s, best first. With a vector of models,
returns a vector of results.

`sequences` is a vector of [`Sequence`](@ref)s, the path of a file, or an `IO`. In a file, a
FASTA file is parsed while it is searched, so that it can be much larger than memory, unless it
is compressed.

# Options

Thresholds to report targets and, within them, domains:
- `E`, `domE`: E-values up to this one; 10 by default
- `T`, `domT`: or, instead, scores from this one, in bits
Thresholds to consider them significant ("included"):
- `incE`, `incdomE`: E-values up to this one; 0.01 by default
- `incT`, `incdomT`: or, instead, scores from this one, in bits
Or, in place of all of them:
- `cut_ga`, `cut_nc`, `cut_tc`: if `true`, use the gathering, noise or trusted thresholds
  that models from databases such as Pfam have
Calculation of scores and E-values:
- `Z`: number of targets to assume for E-values; by default, the actual number
- `domZ`: number of significant targets to assume for the conditional E-values of domains;
  by default, the number of reported targets
- `nonull2`: if `true`, do not correct scores for biased composition
- `seed`: seed of the random numbers used to tell apart nearby domains, 42 by default; if 0,
  an arbitrary one each time
Filters, which discard most targets quickly:
- `F1`, `F2`, `F3`: P-values to pass the MSV, Viterbi and Forward filters; 0.02, 0.001 and
  1e-5 by default
- `nobias`: if `true`, turn off the filter for biased composition
- `max`: if `true`, turn off all filters; this is much slower, and a little more sensitive
"""
function search(hmms::AbstractVector{ProfileHMM}, sequences; threads::Integer = Threads.nthreads(), kws...)
    results = SearchResult[]
    search(r -> push!(results, r), hmms, sequences; threads, kws...)
    return results
end
search(hmm::ProfileHMM, sequences; kws...) = only(search([hmm], sequences; kws...))

"""
    search(query::Sequence, sequences; popen=0.02, pextend=0.4, mx="BLOSUM62", mxfile=nothing, kws...)

Search for sequences similar to `query`, as `phmmer` does. With a vector of query sequences,
returns a vector of results.

The model of the query is made by [`build`](@ref), which explains the arguments above. The others
are those of a search with a profile HMM.
"""
function search(queries::AbstractVector{Sequence}, sequences; kws...)
    results = SearchResult[]
    search(r -> push!(results, r), queries, sequences; kws...)
    return results
end
search(query::Sequence, sequences; kws...) = only(search([query], sequences; kws...))

function search_with_sequences(f, queries, sequences; threads::Integer = Threads.nthreads(), kws...)
    forscores, others = take_options(kws, SCORE_SYSTEM_OPTIONS)
    calibration, others = take_options(others, CALIBRATION_OPTIONS)
    calibration = BuildOptions(; calibration...).calibration
    options = SearchOptions(; calibration.seed, others...)
    system = ScoreSystem(query_alphabet(queries); forscores...)
    return search(f, sequence_queries(queries, system, calibration, threads), sequences, options, threads)
end

"""
    search(f, hmms, sequences; kws...)

Call `f(result)` for each model in turn. This does not keep the results of all models in
memory, and `hmms` can be any iterator, such as an [`HMMReader`](@ref). It can also be an iterator of
[`Sequence`](@ref)s, such as a [`SequenceReader`](@ref), if that is its `eltype`.
"""
function search(f, queries, sequences; threads::Integer = Threads.nthreads(), options...)
    eltype(queries) <: Sequence && return search_with_sequences(f, queries, sequences; threads, options...)
    return search(f, queries, sequences, SearchOptions(; options...), threads)
end

function search(f, hmms, sequences, options::SearchOptions, threads::Integer)
    database, abc = nothing, nothing
    # several models go through the database together, to parse it fewer times
    for batch in Iterators.partition(hmms, 64)
        if isnothing(abc)
            abc = model(first(batch)).abc
            database = open_database(sequences, abc)
        end
        for hmm in map(model, batch)
            check_searchable(hmm, abc)
            options.cutoffs === :none || model_cutoffs(hmm, options)
        end
        foreach(f, search_batch(batch, database, abc, options, max(1, Int(threads))))
    end
    return nothing
end

"Check that `hmm` can be part of a search with others that have alphabet `abc`."
function check_searchable(hmm::ProfileHMM, abc::Alphabet)
    hmm.abc === abc || fail("models of different alphabets in one search")
    return isnothing(hmm.evparam) && fail("model ", hmm.name, " is not calibrated")
end

function search_batch(queries, database::Database, abc::Alphabet, options::SearchOptions, threads::Int)
    bg = Background(abc)
    profiles = [SearchProfile(model(q), bg) for q in queries]
    work = blocks(database)
    found = [BlockResult[] for _ in queries]
    guard = ReentrantLock()
    # the workspace and backgrounds of a thread
    state() = (Workspace(options.seed), [set_filter!(Background(abc), p.M, p.composition) for p in profiles])
    started = time()
    parallel_foreach(state, length(work), threads) do (ws, backgrounds), b
        results = search_block(ws, profiles, backgrounds, database, work[b], b, options)
        @lock guard foreach(push!, found, results)
    end
    elapsed = time() - started
    return combine_blocks(found, elapsed) do i, hits, counts, times
        counts.models, counts.nodes = 1, profiles[i].M
        q = queries[i]
        query, previous = q isa SequenceQuery ? (q.sequence, q.previous) : (q, nothing)
        SearchResult(query, hits, counts, options, times...; previous)
    end
end

"Join what was found in all blocks for each query, and make a result with `f(query number, hits, counts, times)`."
function combine_blocks(f, found::Vector{Vector{BlockResult}}, elapsed::Float64)
    total = sum(rs -> sum(r -> r.seconds, rs; init = 0.0), found)
    return map(enumerate(found)) do (i, rs)
        sort!(rs; by = r -> r.block)
        counts = SearchCounts()
        hits = Hit[]
        for r in rs
            for h in r.hits
                h.index += counts.sequences + counts.models # one of them counts targets
                push!(hits, h)
            end
            add!(counts, r.counts)
        end
        seconds = sum(r -> r.seconds, rs; init = 0.0)
        # queries that are searched together share the time that it takes
        f(i, hits, counts, (seconds, total > 0 ? elapsed * seconds / total : 0.0))
    end
end

function search_block(ws, profiles, backgrounds, database, block, b, options)
    seqs = Sequence[]
    each_sequence(sq -> push!(seqs, sq), database, block, first(profiles).abc)
    return map(profiles, backgrounds) do p, bg
        hits = Hit[]
        counts = SearchCounts()
        started = time_ns()
        with_flush_to_zero() do
            for (index, sq) in enumerate(seqs)
                counts.sequences += 1
                counts.residues += length(sq)
                hit = compare!(ws, p, bg, sq, index, options, counts)
                isnothing(hit) || push!(hits, hit)
            end
        end
        BlockResult(b, hits, counts, (time_ns() - started) / 1.0e9)
    end
end
