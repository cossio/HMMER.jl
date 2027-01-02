# Searching DNA databases, on several threads.

"""
    DNASearchResult

The outcome of searching nucleic sequences with a nucleic profile HMM, or models with a sequence:
a vector of [`Hit`](@ref)s, best first. Each of them is one alignment, in its only
[`Domain`](@ref). The coordinates of hits on the reverse strand decrease.

The field `query` is the model or the sequence, `residues` the size of the database for the calculation of
E-values (which counts both strands if both are searched), and `counts` has how many residues
passed each stage of the search.

`MSA(result)` aligns the significant hits to the model. Use [`write_results`](@ref),
[`write_target_table`](@ref) and [`write_dfam_table`](@ref) to print it as `nhmmer` and
`nhmmscan` do.
"""
struct DNASearchResult <: AbstractVector{Hit}
    query::Union{ProfileHMM, Sequence}
    scan::Bool                  # whether the targets are models
    hits::Vector{Hit}           # reported ones
    counts::SearchCounts
    residues::Int
    options::SearchOptions
    # widths of columns; as in HMMER, hits below the thresholds count too
    name_width::Int
    acc_width::Int
    shown_width::Int            # of accessions, or names if there are none
    position_width::Int
    cpu_seconds::Float64
    elapsed_seconds::Float64
end
Base.size(r::DNASearchResult) = size(r.hits)
Base.getindex(r::DNASearchResult, i::Int) = r.hits[i]

"Whether the coordinates of a hit increase."
forward_strand(h::Hit) = (a = h.domains[1].alignment; a.seq_from < a.seq_to)
"First and last residue of a hit, in increasing order."
span(h::Hit) = (a = h.domains[1].alignment; minmax(a.seq_from, a.seq_to))

function DNASearchResult(hmm::ProfileHMM, hits::Vector{Hit}, counts::SearchCounts, dna_options::DNAOptions, times...)
    options = dna_options.search
    strands = dna_options.strand === :both ? 2 : 1
    residues = isnothing(options.Z) ? counts.residues : trunc(Int, 1.0e6 * options.Z) * strands
    # each hit is the best of a window of `max_length`; there are this many of them
    log_n = log(Float64(Float32(residues) / Float32(hmm.max_length)))
    for h in hits
        h.log_pvalue += log_n
    end
    T, incT = options.T, options.incT
    if options.cutoffs !== :none
        T = incT = first(model_cutoffs(hmm, options))
    end
    sort!(hits; by = h -> (h.index, position_key(h)...), alg = Base.Sort.MergeSort)
    return DNASearchResult(hmm, false, hits, counts, residues, options, h -> sort_key(h, options), _ -> (T, incT), times...)
end

position_key(h::Hit) = (!forward_strand(h), span(h)[1], -span(h)[2])

"""
Make the result from all `hits`, which must be sorted by target and position. Their `log_pvalue`
is for the whole database, `rank(hit)` is higher for those that go first, and `cutoffs(hit)`
are the scores to report it and to include it, if not `nothing`.
"""
function DNASearchResult(query, scan::Bool, hits::Vector{Hit}, counts::SearchCounts, residues::Int, options::SearchOptions, rank, cutoffs, cpu_seconds, elapsed_seconds)
    width(f) = maximum(f, hits; init = 0)
    widths = (
        width(h -> ncodeunits(h.name)), width(h -> ncodeunits(something(h.acc, ""))),
        width(h -> ncodeunits(shown_name(h, true))), width(h -> ndigits(last(span(h)))),
    )
    hits = without_duplicates(hits)
    sort!(hits; by = h -> (-rank(h), h.name, !forward_strand(h), h.domains[1].alignment.seq_from), alg = Base.Sort.MergeSort)
    for h in hits
        d = h.domains[1]
        d.log_pvalue = h.log_pvalue
        h.evalue = d.i_evalue = d.c_evalue = evalue(h.log_pvalue, 1.0)
        T, incT = cutoffs(h)
        h.reported = d.reported = isnothing(T) ? h.evalue <= options.E : h.score >= T
        h.included = d.included = h.reported && (isnothing(incT) ? h.evalue <= options.incE : h.score >= incT)
    end
    return DNASearchResult(query, scan, filter(h -> h.reported, hits), counts, residues, options, widths..., cpu_seconds, elapsed_seconds)
end

"""
Of the hits that are essentially the same, keep the best. They come from windows that
overlap. `hits` must be sorted by position.
"""
function without_duplicates(hits::Vector{Hit})
    length(hits) < 2 && return hits
    keep = trues(length(hits))
    j = 1
    for i in 2:length(hits)
        if same_hit(hits[i], hits[j], hits[i - 1])
            worse = hits[i].log_pvalue < hits[j].log_pvalue ? j : i
            keep[worse] = false
            worse == j && (j = i)
        else
            j = i
        end
    end
    return hits[keep]
end

function same_hit(a::Hit, b::Hit, previous::Hit)
    a.name == previous.name && a.index == previous.index && forward_strand(a) == forward_strand(b) || return false
    x, y = a.domains[1].alignment, b.domains[1].alignment
    min(x.hmm_to, y.hmm_to) >= max(x.hmm_from, y.hmm_from) || return false
    (from_a, to_a), (from_b, to_b) = span(a), span(b)
    (abs(from_a - from_b) <= 3 || abs(to_a - to_b) <= 3) && return true
    overlap = min(to_a, to_b) - max(from_a, from_b) + 1
    return overlap >= 0.95 * (to_a - from_a + 1) || overlap >= 0.95 * (to_b - from_b + 1)
end

# --- Dividing the database ------------------------------------------------------------

# Targets are searched in windows of this many new residues, after some of the previous ones
# so that no hit is missed.
const DNA_WINDOW = 2^18
# Residues to have in memory at once, at least
const DNA_BATCH = 2^26

"A part of sequence number `index` of a batch: residues `from:to` are new in this window."
struct Chunk
    index::Int
    from::Int
    to::Int
end

"Divide the sequences into jobs of several chunks, with about `DNA_WINDOW` residues each."
function dna_jobs(seqs::Vector{Sequence})
    jobs = Vector{Chunk}[]
    current = Chunk[]
    n = 0
    for (index, sq) in enumerate(seqs), from in 1:DNA_WINDOW:length(sq)
        to = min(from + DNA_WINDOW - 1, length(sq))
        push!(current, Chunk(index, from, to))
        n += to - from + 1
        if n >= DNA_WINDOW
            push!(jobs, current)
            current, n = Chunk[], 0
        end
    end
    isempty(current) || push!(jobs, current)
    return jobs
end

nucleic_sequence(sq::Sequence, abc::Alphabet) =
    isnothing(sq.abc) ? digitized(sq, abc) : isnucleic(sq.abc) ? sq : fail("sequence ", sq.name, " is not a nucleic acid")

"""
Call `f` with one vector of sequences after another, of up to `most` sequences and about
`residues` residues. The next one is read in the meantime.
"""
function each_batch(f, sequences, abc::Alphabet, most::Int, residues::Int)
    state = Ref{Any}(nothing)
    function read_batch() # on another task, so its variables must not have the names of those below
        seqs, n = Sequence[], 0
        while n < residues && length(seqs) < most
            item = isnothing(state[]) ? iterate(sequences) : iterate(sequences, state[])
            isnothing(item) && break
            sq, state[] = item
            push!(seqs, nucleic_sequence(sq, abc))
            n += length(sq)
        end
        return seqs
    end
    batch = read_batch()
    while !isempty(batch)
        reading = Threads.@spawn read_batch()
        f(batch)
        batch = fetch(reading)
    end
    return
end

function reverse_complement!(out::Vector{UInt8}, dsq::AbstractVector{UInt8}, abc::Alphabet)
    resize!(out, length(dsq))
    table = abc.complement
    for (i, x) in enumerate(dsq)
        @inbounds out[end - i + 1] = table[x + 1]
    end
    return out
end

"""
    search_dna(query, sequences; kws...)

Search nucleic `sequences`, of any length, for matches to a nucleic [`ProfileHMM`](@ref), as
`nhmmer` does. Returns a [`DNASearchResult`](@ref): a vector of the [`Hit`](@ref)s, best first. With
a vector of queries, returns a vector of results, and `search_dna(f, queries, sequences; kws...)`
calls `f(result)` for each query in turn, where `queries` can be any iterator.

A query can also be an [`MSA`](@ref) or a [`Sequence`](@ref), from which [`build`](@ref) makes a
model: the field `query` of the result.

`sequences` is a vector of [`Sequence`](@ref)s, or a file or `IO`.

The options are those of `nhmmer`:
- `E=10`: report hits with E-values up to this one. `T`: report those with at least this score
  in bits, instead.
- `incE=0.01`, `incT`: likewise, for the hits to consider significant.
- `cut_ga`, `cut_nc`, `cut_tc`: use the gathering, noise or trusted cutoff of the model for all
  thresholds.
- `F1=0.02`, `F2=3e-3`, `F3=3e-5`: P-value thresholds of the SSV, Viterbi and Forward filters.
  `nobias` turns off the filter for biased composition, and `max` all the filters after the
  first one.
- `nonull2`: do not correct scores for biased composition.
- `Z`: size in megabases to assume for the database in the calculation of E-values; by default,
  the actual one.
- `watson`, `crick`: search only the given strand of the sequences, or only the reverse one.
- `w_length`: upper bound on the length of hits. With `w_beta`, it is such that the model emits
  longer sequences with this probability. By default it is taken from the model.
- `popen=0.03125`, `pextend=0.75`, `mx="DNA1"`, `mxfile`: gap probabilities and score matrix for the
  models of queries that are sequences, as in [`build`](@ref).
- `seed=42`: seeds the sampling that separates overlapping hits; 0 picks an arbitrary seed.
- `threads`: number of threads to use.
"""
function search_dna(queries::AbstractVector, sequences; kws...)
    results = DNASearchResult[]
    search_dna(r -> push!(results, r), queries, sequences; kws...)
    return results
end
search_dna(query::Union{ProfileHMM, MSA, Sequence}, sequences; kws...) = only(search_dna([query], sequences; kws...))

function search_dna(f, queries, sequences; threads::Integer = Threads.nthreads(), kws...)
    scoring, others = take_options(kws, SCORE_SYSTEM_OPTIONS)
    options = DNAOptions(; others...)
    window = filter(!isnothing ∘ last, pairs((; options.w_beta, options.w_length)))
    targets = dna_targets(sequences)
    systems = Dict{Alphabet, ScoreSystem}()
    for batch in Iterators.partition(queries, 64)
        prepared = [nucleic_model(dna_query_model(query, systems, scoring, window), options) for query in batch]
        foreach(f, search_dna_batch(prepared, targets, options, max(1, Int(threads))))
    end
    return nothing
end

"""
The model of a query. `systems` has the scores to make those of sequences, by alphabet, and they are
added as they are needed, from the options `scoring`. `window` has the options about the length of hits.
"""
dna_query_model(hmm::ProfileHMM, systems, scoring, window) = hmm
function dna_query_model(msa::MSA, systems, scoring, window)
    abc = alignment_alphabet(msa)
    check_nucleic(abc)
    return build(msa; abc, window...)
end
function dna_query_model(sq::Sequence, systems, scoring, window)
    abc = something(sq.abc, DNA)
    check_nucleic(abc)
    system = get!(() -> ScoreSystem(abc; popen = DNA_GAP_OPEN, pextend = DNA_GAP_EXTEND, scoring...), systems, abc)
    return build(sq, system)
end
check_nucleic(abc::Alphabet) = isnucleic(abc) || fail("Invalid alphabet type in query for nhmmer. Expect DNA or RNA.")

"Check that `hmm` can be used to search DNA, and set the maximum length of hits."
function nucleic_model(hmm::ProfileHMM, options::DNAOptions)
    isnucleic(hmm.abc) || fail("Invalid alphabet type in query ", hmm.name, ". Expect DNA or RNA.")
    isnothing(hmm.evparam) && fail("model ", hmm.name, " is not calibrated")
    options.search.cutoffs === :none || model_cutoffs(hmm, options.search)
    (; w_length, w_beta) = options
    max_length = !isnothing(w_length) ? w_length :
        something(w_beta, 0) > 0 ? maximum_length(hmm, w_beta) :
        hmm.max_length < 0 ? maximum_length(hmm) : hmm.max_length
    return max_length == hmm.max_length ? hmm : with_fields(hmm; max_length)
end

"The contents of a file of sequences. Unlike a `SequenceReader`, it can be read several times."
struct LoadedSequences
    data::Vector{UInt8}
    source::String                  # file name, or an empty string
    format::Union{Symbol, Nothing}
end

"""
What [`search_dna`](@ref) searches: `LoadedSequences` or a collection of sequences. The format of files is detected if it is `nothing`.
"""
function dna_targets(input::Input; format = nothing)
    fmt = maybe(f -> known_format(ALL_FORMATS, f, "sequence database file"), format)
    data = input isa IO ? maybe_gunzip(read(input)) : read_file(input)
    return LoadedSequences(data, input isa IO ? "" : input, fmt)
end
dna_targets(sequences) = sequences

sequence_source(file::LoadedSequences, abc::Alphabet) = SequenceReader(file.data, file.source; file.format, abc)
sequence_source(sequences, ::Alphabet) = sequences

function search_dna_batch(hmms, sequences, options::DNAOptions, threads::Int)
    abc = first(hmms).abc
    models = long_target_profiles(hmms, abc, options.search)
    hits = [Hit[] for _ in hmms]
    counts = [SearchCounts() for _ in hmms]
    seconds = zeros(length(hmms))
    pool = Channel{Any}(threads)
    foreach(_ -> put!(pool, (Workspace(options.search.seed), LongTargetState.(models))), 1:threads)
    started = time()
    offset = 0
    each_batch(sequence_source(sequences, abc), abc, typemax(Int), DNA_BATCH) do seqs
        jobs = dna_jobs(seqs)
        results = parallel_map(() -> take!(pool), jobs, threads; finish = s -> put!(pool, s)) do (ws, states), job
            [search_chunks(ws, st, seqs, job, offset, options) for st in states]
        end
        for job in results, (m, (found, n, elapsed)) in enumerate(job)
            append!(hits[m], found)
            add!(counts[m], n)
            seconds[m] += elapsed
        end
        offset += length(seqs)
    end
    elapsed = time() - started
    for (c, hmm) in zip(counts, hmms)
        c.sequences, c.models, c.nodes = offset, 1, hmm.M
    end
    total = sum(seconds)
    return map(eachindex(hmms)) do m
        DNASearchResult(hmms[m], hits[m], counts[m], options, seconds[m], total > 0 ? elapsed * seconds[m] / total : 0.0)
    end
end

function search_chunks(ws::Workspace, st::LongTargetState, seqs::Vector{Sequence}, chunks::Vector{Chunk}, offset::Int, options::DNAOptions)
    hits, counts = Hit[], SearchCounts()
    reversed = UInt8[]
    started = time_ns()
    with_flush_to_zero() do
        for c in chunks
            sq = seqs[c.index]
            from = c.from == 1 ? 1 : c.from - min(st.model.max_length, DNA_WINDOW)
            window = view(sq.residues, from:(c.to))
            origin(start, complement) = Origin(offset + c.index, sq.name, sq.acc, sq.desc, start, complement, length(sq))
            if options.strand !== :crick
                counts.residues += c.to - c.from + 1
                search_long_target!(hits, ws, st, window, origin(from, false), options.search, counts)
            end
            if options.strand !== :watson
                counts.residues += c.to - c.from + 1
                reverse_complement!(reversed, window, st.model.p.abc)
                search_long_target!(hits, ws, st, reversed, origin(c.to, true), options.search, counts)
            end
        end
    end
    return hits, counts, (time_ns() - started) / 1.0e9
end
