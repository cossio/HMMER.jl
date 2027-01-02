# Comparing sequences to a database of models, on several threads.

# Models prepared in memory, or a pressed database
const ModelDatabase = Union{Vector{SearchProfile}, PressedDatabase}
const DNAModelDatabase = Union{Vector{LongTargetProfile}, PressedDatabase}

filter_model(db::Vector{SearchProfile}, i::Int) = db[i]
filter_model(db::PressedDatabase, i::Int) = PressedModel(db, i)
full_profile(db::Vector{SearchProfile}, i::Int) = db[i]
full_profile(db::PressedDatabase, i::Int) = SearchProfile(db, PressedModel(db, i))

alphabet(db::PressedDatabase) = db.abc
alphabet(db::Vector{SearchProfile}) = first(db).abc
alphabet(db::Vector{LongTargetProfile}) = first(db).p.abc

model_lengths(db::PressedDatabase) = db.lengths
model_lengths(db::Vector{SearchProfile}) = [p.M for p in db]
model_lengths(db::Vector{LongTargetProfile}) = [m.p.M for m in db]

"Give a hit the name of the model that it is a match to."
function name_hit!(h::Hit, hmm::ProfileHMM)
    h.name, h.acc, h.desc = hmm.name, hmm.acc, hmm.desc
    return h
end

# Blocks are divided by the memory that the MSV filter reads, so that it can stay in the cache
# while each of several queries goes through it.
const MODEL_BLOCK_SIZE = 2^19
function blocks(db::ModelDatabase)
    bytes = [2 * nsegments(M, PRESSED_LANES) * PRESSED_LANES * alphabet(db).Kp for M in model_lengths(db)]
    return blocks_of(length(db), cumsum(bytes), MODEL_BLOCK_SIZE)
end

"Open models to scan: the path of a file, pressed or not, or the models themselves."
open_models(db::PressedDatabase, ::Integer) = db
open_models(path::AbstractString, threads::Integer) =
    ispressed(path) ? PressedDatabase(path) : open_models(read_hmms(path), threads)
function open_models(hmms, threads::Integer)
    hmms = collect(ProfileHMM, hmms)
    isempty(hmms) && fail("there are no models to scan")
    abc = first(hmms).abc
    foreach(hmm -> check_searchable(hmm, abc), hmms)
    bg = Background(abc)
    return parallel_map(hmm -> SearchProfile(hmm, bg), hmms, threads)
end

"""
    scan(sequence, hmms; threads=Threads.nthreads(), options...)

Search a collection of models for those that match a sequence, as `hmmscan` does. Returns a
[`SearchResult`](@ref): a vector of the [`Hit`](@ref)s, best first. With a vector of sequences,
the path of a file of sequences, or an `IO`, returns a vector of results.

`hmms` is a vector of [`ProfileHMM`](@ref)s or the path of a file. A large file is best prepared
with [`hmmpress`](@ref) once: then its models are not read whole, but only what is needed of each.

The options are those of [`search`](@ref). Targets are models here, so that `E` and `Z` are
about the number of models.
"""
scan(sequence::Sequence, hmms; kws...) = only(scan([sequence], hmms; kws...))
function scan(sequences, hmms; kws...)
    results = SearchResult[]
    scan(r -> push!(results, r), sequences, hmms; kws...)
    return results
end

"""
    scan(f, sequences, hmms; kws...)

Call `f(result)` for each sequence in turn. This does not keep the results of all sequences in
memory, and `sequences` can be any iterator, such as a [`SequenceReader`](@ref).
"""
scan(f, sequences, hmms; threads::Integer = Threads.nthreads(), options...) =
    scan(f, sequences, open_models(hmms, threads), SearchOptions(; options...), threads)

scan(f, path::Input, db::ModelDatabase, options::SearchOptions, threads::Integer) =
    scan(f, SequenceReader(path; abc = alphabet(db)), db, options, threads)
function scan(f, sequences, db::ModelDatabase, options::SearchOptions, threads::Integer)
    # several sequences go through the database together, to read it fewer times
    for batch in Iterators.partition(sequences, 64)
        queries = [digitized(sq, alphabet(db)) for sq in batch]
        for sq in queries
            length(sq) <= MAX_TARGET_LENGTH || fail("query sequence ", sq.name, " is longer than ", MAX_TARGET_LENGTH, " residues")
        end
        foreach(f, scan_batch(queries, db, options, max(1, Int(threads))))
    end
    return nothing
end

function scan_batch(queries::Vector{Sequence}, db::ModelDatabase, options::SearchOptions, threads::Int)
    work = blocks(db)
    found = [BlockResult[] for _ in queries]
    guard = ReentrantLock()
    state() = (Workspace(options.seed), Background(alphabet(db)))
    started = time()
    parallel_foreach(state, length(work), threads) do (ws, bg), b
        results = scan_block(ws, bg, queries, db, work[b], b, options)
        @lock guard foreach(push!, found, results)
    end
    return combine_blocks(found, time() - started) do i, hits, counts, times
        counts.sequences, counts.residues = 1, length(queries[i])
        SearchResult(queries[i], hits, counts, options, times...; scan = true)
    end
end

function scan_block(ws::Workspace, bg::Background, queries::Vector{Sequence}, db::ModelDatabase, block::UnitRange{Int}, b::Int, options::SearchOptions)
    models = [filter_model(db, i) for i in block]
    nodes = sum(m -> m.M, models)
    # profiles are only needed for models that pass the first filter
    profiles = Vector{Union{SearchProfile, Nothing}}(nothing, length(block))
    return GC.@preserve db map(queries) do sq
        hits = Hit[]
        counts = SearchCounts(; models = length(block), nodes)
        started = time_ns()
        with_flush_to_zero() do
            scan_models!(hits, ws, bg, sq, db, block, models, profiles, options, counts)
        end
        BlockResult(b, hits, counts, (time_ns() - started) / 1.0e9)
    end
end

function scan_models!(hits, ws::Workspace, bg::Background, sq::Sequence, db::ModelDatabase, block::UnitRange{Int}, models::Vector, profiles, options::SearchOptions, counts::SearchCounts)
    dsq = sq.residues
    L = length(dsq)
    L == 0 && return nothing
    lm = LengthModel(L)
    set_length!(bg, L)
    null_sc = null_score(bg, L)
    for (i, m) in enumerate(models)
        msv_sc = GC.@preserve dsq msv_score(m, lm, ws.bytes, pointer(dsq), L)
        passes_msv(m, msv_sc, null_sc, options) || continue
        counts.msv += 1
        p = @something profiles[i] (profiles[i] = full_profile(db, block[i]))
        set_filter!(bg, p.M, p.composition)
        hit = compare_rest!(ws, p, bg, lm, sq, msv_sc, null_sc, i, options, counts)
        isnothing(hit) && continue
        push!(hits, name_hit!(hit, p.hmm))
    end
    return
end
