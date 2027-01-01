# Comparing nucleic sequences to a database of models, on several threads.

ssv_model(model::LongTargetProfile, ::Int) = model
function ssv_model(db::PressedDatabase, i::Int)
    m = PressedModel(db, i)
    n = nsegments(m.M, PRESSED_LANES) * PRESSED_LANES * db.abc.Kp
    scores = GC.@preserve db copy(unsafe_wrap(Array, m.msv_scores, n))
    return SSVModel(m.M, m.evparam, m.bias_b, m.tbm_b, m.tec_b, restripe_costs(scores, m.M, db.abc.Kp), max_length(db, i))
end
ssv_model(models::Vector{LongTargetProfile}, i::Int) = models[i]

long_target_profile(models::Vector{LongTargetProfile}, i::Int) = models[i]
long_target_profile(db::PressedDatabase, i::Int) = LongTargetProfile(read_model(db, i), Background(db.abc))

model_hmm(models::Vector{LongTargetProfile}, i::Int) = models[i].p.hmm
model_hmm(db::PressedDatabase, i::Int) = read_model(db, i)

const DNAModelDatabase = Union{Vector{LongTargetProfile},PressedDatabase}

"Open nucleic models to scan: the path of a file, pressed or not, or the models themselves."
open_dna_models(path::AbstractString, threads::Integer) =
    ispressed(path) ? open_dna_models(PressedDatabase(path), threads) : open_dna_models(read_hmms(path), threads)
function open_dna_models(db::PressedDatabase, ::Integer)
    isnucleic(db.abc) || fail("HMM file ", db.path, " does not have nucleic models")
    all(i -> max_length(db, i) > 0, 1:length(db)) || fail("No MAXL field in model(s); is this an old model format?")
    return db
end
function open_dna_models(hmms, threads::Integer)
    hmms = [nucleic_model(hmm, DNAOptions()) for hmm in hmms]
    isempty(hmms) && fail("there are no models to scan")
    allequal(hmm.abc for hmm in hmms) || fail("models of different alphabets in one search")
    models = Vector{LongTargetProfile}(undef, length(hmms))
    parallel_foreach((_, i) -> models[i] = LongTargetProfile(hmms[i], Background(hmms[i].abc)), () -> nothing, length(hmms), threads)
    return models
end

"""
    scan_dna(sequence, hmms; threads=Threads.nthreads(), options...)

Search a collection of nucleic models for those that match a nucleic sequence, on both strands,
as `nhmmscan` does. Returns a [`DNASearchResult`](@ref): a vector of the [`Hit`](@ref)s, best
first, which have the names of the models. With a vector of sequences, or the path of a file of
sequences, returns a vector of results, and `scan_dna(f, sequences, hmms; kws...)` calls
`f(result)` for each sequence in turn.

`hmms` is a vector of [`ProfileHMM`](@ref)s or the path of a file. A large file is best prepared
with [`hmmpress`](@ref) once.

The options are those of [`search_dna`](@ref), except `Z`, `w_length`, `w_beta` and the ones for
databases made by `makehmmerdb`; and `max` raises `F1` to 0.3. E-values are for the number of models and the length of the
sequence.
"""
scan_dna(sequence::Sequence, hmms; kws...) = only(scan_dna([sequence], hmms; kws...))
function scan_dna(sequences, hmms; kws...)
    results = DNASearchResult[]
    scan_dna(r -> push!(results, r), sequences, hmms; kws...)
    return results
end
function scan_dna(f, sequences, hmms; threads::Integer=Threads.nthreads(), kws...)
    for (name, _) in kws
        name in (:Z, :w_length, :w_beta) || startswith(String(name), "seed_") || continue
        throw(ArgumentError("unknown option for a scan of models: $name"))
    end
    DNAOptions(; kws...) # throws if they are not valid
    db = open_dna_models(hmms, threads)
    return scan_dna(f, sequences, db, DNAOptions(db; kws...), threads)
end

model_alphabet(db::PressedDatabase) = db.abc
model_alphabet(models::Vector{LongTargetProfile}) = first(models).p.abc

scan_dna(f, path::AbstractString, db::DNAModelDatabase, options::DNAOptions, threads::Integer) =
    scan_dna(f, SequenceReader(path; abc=model_alphabet(db)), db, options, threads)
function scan_dna(f, sequences, db::DNAModelDatabase, options::DNAOptions, threads::Integer)
    abc = model_alphabet(db)
    # several sequences go through the database together, to prepare the models fewer times
    each_batch(sequences, abc, 64, SCAN_BATCH) do batch
        foreach(f, scan_dna_batch(batch, db, options, max(1, Int(threads))))
    end
    return nothing
end

# Residues of the queries to compare to the database at once, at least
const SCAN_BATCH = 2^22

function scan_dna_batch(queries::Vector{Sequence}, db::DNAModelDatabase, options::DNAOptions, threads::Int)
    abc = model_alphabet(db)
    n = length(db)
    strands = options.strand === :both ? [true, false] : [options.strand === :crick]
    reversed = [true in strands ? reverse_complement!(UInt8[], sq.residues, abc) : UInt8[] for sq in queries]
    # with few models, the strands are separate jobs
    jobs = n < 2threads ? [(i, (s,)) for i in 1:n for s in strands] : [(i, Tuple(strands)) for i in 1:n]
    found = [Vector{Any}(undef, length(jobs)) for _ in queries]
    started = time()
    parallel_foreach(() -> (Workspace(options.search.seed), Background(abc), Window[]), length(jobs), threads) do (ws, bg, windows), j
        i, complements = jobs[j]
        scan_model!(found, j, ws, bg, windows, queries, reversed, db, i, complements, options.search)
    end
    elapsed = time() - started
    total = sum(rs -> sum(last, rs; init=0.0), found)
    return map(queries, found) do sq, results
        hits, counts = Hit[], SearchCounts()
        for (h, c, _) in results
            append!(hits, h)
            add!(counts, c)
        end
        seconds = sum(last, results; init=0.0)
        counts.sequences, counts.models = 1, n
        counts.nodes = sum(i -> model_length(db, i), 1:n)
        # as HMMER, which counts the given strand even if it is not searched
        counts.residues = length(sq) * (options.strand === :watson ? 1 : 2)
        dna_scan_result(sq, hits, counts, db, options, seconds, total > 0 ? elapsed * seconds / total : 0.0)
    end
end

model_length(db::PressedDatabase, i::Int) = db.lengths[i]
model_length(models::Vector{LongTargetProfile}, i::Int) = models[i].p.M
max_length(models::Vector{LongTargetProfile}, i::Int) = models[i].max_length

"Compare model `i` to all queries, and store what is found in element `j` of each element of `found`."
function scan_model!(found, j::Int, ws::Workspace, bg::Background, windows::Vector{Window}, queries, reversed, db::DNAModelDatabase, i::Int, complements, options::SearchOptions)
    first_model = ssv_model(db, i)
    st = nothing # the rest is only needed for models that pass the first filter
    for (q, sq) in enumerate(queries)
        hits, counts = Hit[], SearchCounts()
        started = time_ns()
        L = length(sq)
        for complement in complements
            L > 0 || continue
            dsq = complement ? reversed[q] : sq.residues
            empty!(windows)
            with_flush_to_zero(() -> GC.@preserve dsq ssv_windows!(windows, first_model, bg, ws.bytes, pointer(dsq), L, options.F1))
            isempty(windows) && continue
            if isnothing(st)
                st = LongTargetState(long_target_profile(db, i))
                options.cutoffs === :none || model_cutoffs(st.model.p.hmm, options) # fails if it does not have them
            end
            hmm = st.model.p.hmm
            origin = Origin(i, sq.name, sq.acc, sq.desc, complement ? L : 1, complement, L)
            from = length(hits)
            with_flush_to_zero(() -> search_windows!(hits, ws, st, windows, dsq, origin, options, counts))
            for h in view(hits, (from + 1):length(hits))
                h.name, h.acc, h.desc = hmm.name, something(hmm.acc, ""), something(hmm.desc, "")
            end
        end
        found[q][j] = (hits, counts, (time_ns() - started) / 1e9)
    end
end

function dna_scan_result(sq::Sequence, hits::Vector{Hit}, counts::SearchCounts, db::DNAModelDatabase, dna_options::DNAOptions, times...)
    options = dna_options.search
    searched = length(sq) * (dna_options.strand === :both ? 2 : 1)
    for h in hits
        h.log_pvalue += log(Float64(Float32(searched) / Float32(max_length(db, h.index))))
        h.log_pvalue += log(Float64(Float32(counts.models)))
    end
    thresholds = Dict{Int,Float32}()
    if options.cutoffs !== :none
        foreach(i -> thresholds[i] = first(model_cutoffs(model_hmm(db, i), options)), unique(h.index for h in hits))
    end
    cutoffs(h) = (x = get(thresholds, h.index, nothing); isnothing(x) ? (options.T, options.incT) : (x, x))
    sort!(hits; by=h -> (h.name, position_key(h)...), alg=Base.Sort.MergeSort)
    return DNASearchResult(sq, true, hits, counts, counts.residues, options, h -> -h.log_pvalue, cutoffs, times...)
end

"""
    write_alignment_scores(io, result, hmms)

Likewise, for the result of a scan of `hmms`, a vector of models or the path of their file.
"""
write_alignment_scores(io::IO, r::DNASearchResult, hmms) = write_alignment_scores(io, r, open_dna_models(hmms, Threads.nthreads()))
function write_alignment_scores(io::IO, r::DNASearchResult, db::DNAModelDatabase)
    profiles = Dict{Int,SearchProfile}()
    for h in r
        p = get!(() -> SearchProfile(model_hmm(db, h.index), Background(model_alphabet(db))), profiles, h.index)
        write_alignment_scores(io, r, h, p)
    end
end
