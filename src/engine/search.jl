# Searching sequence databases, on several threads.

const Database = Union{Vector{Sequence},SequenceReader}

# A database is divided into blocks: ranges of a vector, or of the bytes of a FASTA file,
# which each thread then parses for itself.
const BLOCK_SIZE = 2^17 # residues or bytes, roughly

blocks(seqs::Vector{Sequence}) = blocks_of(length(seqs), cumsum(length.(seqs)))
function blocks_of(n::Int, cumulative::Vector{Int})
    out = UnitRange{Int}[]
    from, done = 1, 0
    for i in 1:n
        if i == n || cumulative[i] - done >= BLOCK_SIZE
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

"Open a sequence file to search. FASTA files are parsed as they are searched."
open_database(path::AbstractString, abc::Alphabet) = open_database(SequenceReader(path; abc), abc)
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
    search(hmm, sequences; E=10, domE=10, incE=0.01, incdomE=0.01, Z=nothing, threads=Threads.nthreads())

Search `sequences` for matches to a profile HMM, as `hmmsearch` does. Returns a
[`SearchResult`](@ref): a vector of the [`Hit`](@ref)s, best first. With a vector of models,
returns a vector of results.

`sequences` is a vector of [`Sequence`](@ref)s or the path of a file. In the latter case, a
FASTA file is parsed while it is searched, so that it can be much larger than memory, unless it
is compressed.

Sequences with an E-value up to `E`, and domains up to `domE`, are reported; `incE` and
`incdomE` are the thresholds to consider them significant. `Z` is the number of sequences to
assume in the calculation of E-values; by default, the actual number.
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
function search(f, hmms, sequences; threads::Integer=Threads.nthreads(), E=10.0, domE=10.0, incE=0.01, incdomE=0.01, Z=nothing)
    options = SearchOptions(; E, domE, incE, incdomE, Z)
    all(>(0), (E, domE, incE, incdomE, something(Z, 1))) ||
        throw(ArgumentError("E-value thresholds and Z must be positive"))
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
    state() = (Workspace(), [set_filter!(Background(abc), p.M, p.composition) for p in profiles])
    started = time()
    parallel_foreach(state, length(work), threads) do (ws, backgrounds), b
        results = search_block(ws, profiles, backgrounds, database, work[b], b, options)
        @lock guard foreach(push!, found, results)
    end
    elapsed = time() - started
    total = sum(rs -> sum(r -> r.seconds, rs; init=0.0), found)
    return map(profiles, found) do p, rs
        sort!(rs; by=r -> r.block)
        counts = SearchCounts()
        hits = Hit[]
        for r in rs
            for h in r.hits
                h.index += counts.sequences
                push!(hits, h)
            end
            add!(counts, r.counts)
        end
        seconds = sum(r -> r.seconds, rs; init=0.0)
        # models that are searched together share the time that it takes
        SearchResult(p.hmm, hits, counts, options, seconds, total > 0 ? elapsed * seconds / total : 0.0)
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
                hit = compare!(ws, p, bg, sq, index, options, counts)
                isnothing(hit) || push!(hits, hit)
            end
        end
        BlockResult(b, hits, counts, (time_ns() - started) / 1e9)
    end
end
