# Searching sequence databases, on several threads.

const Database = Union{Vector{Sequence},SequenceReader}

# A database is divided into blocks: ranges of a vector, or of the bytes of a FASTA file,
# which each thread then parses for itself.
const BLOCK_SIZE = 2^17 # residues or bytes, roughly

blocks(seqs::Vector{Sequence}) = blocks_of(length(seqs), cumsum(length.(seqs)))
function blocks_of(n::Int, cumulative::Vector{Int}, block_size::Int=BLOCK_SIZE)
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
end
function each_sequence(f, r::SequenceReader, block, abc::Alphabet)
    r = SequenceReader(LineReader(r.lines.data, first(block)), r.source, r.format, abc, r.inmap, nothing, nothing, 0)
    while r.lines.pos <= last(block)
        sq = read_next(r)
        isnothing(sq) && break
        f(sq)
    end
end
function digitized(sq::Sequence, abc::Alphabet)
    sq.abc === abc && return sq
    isnothing(sq.abc) || fail("sequence ", sq.name, " and the model have different alphabets")
    return Sequence(sq.name, digitize(abc, sq.residues, sq.name), abc; sq.acc, sq.desc, sq.ss, sq.taxid)
end

"A file to open when the alphabet of the models is known. `format` can be `nothing`, to detect it."
struct SequenceFile
    input::Input
    format::Union{String,Symbol,Nothing}
end

"Open a sequence file to search. FASTA files are parsed as they are searched."
open_database(path::Input, abc::Alphabet) = open_database(SequenceFile(path, nothing), abc)
open_database(f::SequenceFile, abc::Alphabet) = open_database(SequenceReader(f.input; f.format, abc), abc)
open_database(r::SequenceReader, abc::Alphabet) = r.format === :fasta && r.abc === abc ? r : collect(r)
open_database(sequences::Vector{Sequence}, ::Alphabet) = sequences
open_database(sequences, ::Alphabet) = collect(Sequence, sequences)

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
function search(hmms::AbstractVector{ProfileHMM}, sequences; threads::Integer=Threads.nthreads(), kws...)
    results = SearchResult[]
    search(r -> push!(results, r), hmms, sequences; threads, kws...)
    return results
end
search(hmm::ProfileHMM, sequences; kws...) = only(search([hmm], sequences; kws...))

"""
    search(f, hmms, sequences; kws...)

Call `f(result)` for each model in turn. This does not keep the results of all models in
memory, and `hmms` can be any iterator, such as an [`HMMReader`](@ref).
"""
search(f, hmms, sequences; threads::Integer=Threads.nthreads(), options...) =
    search(f, hmms, sequences, SearchOptions(; options...), threads)

function search(f, hmms, sequences, options::SearchOptions, threads::Integer)
    database, abc = nothing, nothing
    # several models go through the database together, to parse it fewer times
    for batch in Iterators.partition(hmms, 64)
        if isnothing(abc)
            abc = first(batch).abc
            database = open_database(sequences, abc)
        end
        for hmm in batch
            hmm.abc === abc || fail("models of different alphabets in one search")
            isnothing(hmm.evparam) && fail("model ", hmm.name, " is not calibrated")
            options.cutoffs === :none || model_cutoffs(hmm, options)
        end
        foreach(f, search_batch(batch, database, abc, options, max(1, Int(threads))))
    end
    return nothing
end

function search_batch(hmms, database::Database, abc::Alphabet, options::SearchOptions, threads::Int)
    bg = Background(abc)
    profiles = [SearchProfile(hmm, bg) for hmm in hmms]
    work = blocks(database)
    found = [BlockResult[] for _ in hmms]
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
        SearchResult(profiles[i].hmm, hits, counts, options, times...)
    end
end

"Join what was found in all blocks for each query, and make a result with `f(query number, hits, counts, times)`."
function combine_blocks(f, found::Vector{Vector{BlockResult}}, elapsed::Float64)
    total = sum(rs -> sum(r -> r.seconds, rs; init=0.0), found)
    return map(enumerate(found)) do (i, rs)
        sort!(rs; by=r -> r.block)
        counts = SearchCounts()
        hits = Hit[]
        for r in rs
            for h in r.hits
                h.index += counts.sequences + counts.models # one of them counts targets
                push!(hits, h)
            end
            add!(counts, r.counts)
        end
        seconds = sum(r -> r.seconds, rs; init=0.0)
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
        BlockResult(b, hits, counts, (time_ns() - started) / 1e9)
    end
end
