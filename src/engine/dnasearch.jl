# Searching DNA databases, on several threads.

"""
Options of a search of DNA. The constructor takes the keyword arguments of [`search_dna`](@ref).
"""
struct DNAOptions
    search::SearchOptions           # thresholds have other defaults than in a protein search
    strand::Symbol                  # :both, :watson or :crick
    # maximum length of hits, or the probability that they are longer, instead of those of the model
    w_length::Union{Int,Nothing}
    w_beta::Union{Float64,Nothing}
end

const SSV_THRESHOLD = 0.02
const DNA_VITERBI_THRESHOLD = 3e-3
const DNA_FORWARD_THRESHOLD = 3e-5

function DNAOptions(;
    watson::Bool=false, crick::Bool=false, w_length=nothing, w_beta=nothing,
    max::Bool=false, F1=nothing, F2=nothing, F3=nothing, nobias::Bool=false, options...,
)
    exclusive(; watson, crick)
    isnothing(w_beta) || 0 <= w_beta <= 1 || throw(ArgumentError("`w_beta` must be between 0 and 1"))
    isnothing(w_length) || w_length >= 4 || throw(ArgumentError("`w_length` must be at least 4"))
    foreach(keys(options)) do name
        name in (:E, :T, :incE, :incT, :cut_ga, :cut_nc, :cut_tc, :nonull2, :Z, :seed) ||
            throw(ArgumentError("unknown option for a search of DNA: $name"))
    end
    SearchOptions(; max, F1, F2, F3, nobias, options...) # throws if they are not compatible
    search = SearchOptions(;
        F1=something(F1, SSV_THRESHOLD), # not even `max` turns this filter off
        F2=something(F2, max ? 1 : DNA_VITERBI_THRESHOLD), F3=something(F3, max ? 1 : DNA_FORWARD_THRESHOLD),
        nobias=nobias || max, options...,
    )
    return DNAOptions(search, watson ? :watson : crick ? :crick : :both, w_length, w_beta)
end

"""
    DNASearchResult

The outcome of searching nucleic sequences with a nucleic profile HMM: a vector of
[`Hit`](@ref)s, best first. Each of them is one alignment, in its only
[`Domain`](@ref). The coordinates of hits on the reverse strand decrease.

The field `query` is the model, `residues` the size of the database for the calculation of
E-values (which counts both strands if both are searched), and `counts` has how many residues
passed each stage of the search.

`MSA(result)` aligns the significant hits to the model. Use [`write_results`](@ref),
[`write_target_table`](@ref) and [`write_dfam_table`](@ref) to print it as `nhmmer` does.
"""
struct DNASearchResult <: AbstractVector{Hit}
    query::Union{ProfileHMM,Sequence}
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

function DNASearchResult(hmm::ProfileHMM, hits::Vector{Hit}, counts::SearchCounts, dna_options::DNAOptions, cpu_seconds, elapsed_seconds)
    options = dna_options.search
    strands = dna_options.strand === :both ? 2 : 1
    residues = isnothing(options.Z) ? counts.residues : trunc(Int, 1e6 * options.Z) * strands
    # each hit is the best of a window of `max_length`; there are this many of them
    log_n = log(Float64(Float32(residues) / Float32(hmm.max_length)))
    for h in hits
        h.log_pvalue += log_n
        h.domains[1].log_pvalue = h.log_pvalue
        h.evalue = h.domains[1].i_evalue = h.domains[1].c_evalue = evalue(h.log_pvalue, 1.0)
    end
    sort!(hits; by=h -> (h.index, !forward_strand(h), span(h)[1], -span(h)[2]), alg=Base.Sort.MergeSort)
    width(f) = maximum(f, hits; init=0)
    widths = (
        width(h -> ncodeunits(h.name)), width(h -> ncodeunits(h.acc)),
        width(h -> ncodeunits(shown_name(h, true))), width(h -> ndigits(last(span(h)))),
    )
    hits = without_duplicates(hits)
    sort!(hits; by=h -> (-sort_key(h, options), h.name, !forward_strand(h), h.domains[1].alignment.seq_from), alg=Base.Sort.MergeSort)
    T, incT = options.T, options.incT
    if options.cutoffs !== :none
        T = incT = first(model_cutoffs(hmm, options))
    end
    for h in hits
        d = h.domains[1]
        h.reported = d.reported = isnothing(T) ? h.evalue <= options.E : h.score >= T
        h.included = d.included = h.reported && (isnothing(incT) ? h.evalue <= options.incE : h.score >= incT)
    end
    return DNASearchResult(hmm, false, filter(h -> h.reported, hits), counts, residues, options, widths..., cpu_seconds, elapsed_seconds)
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

"Call `f` with one vector of sequences after another. The next one is read in the meantime."
function each_batch(f, sequences, abc::Alphabet, threads::Int)
    state = Ref{Any}(nothing)
    function next_batch()
        batch, n = Sequence[], 0
        while n < DNA_BATCH
            item = isnothing(state[]) ? iterate(sequences) : iterate(sequences, state[])
            isnothing(item) && break
            sq, state[] = item
            push!(batch, nucleic_sequence(sq, abc))
            n += length(sq)
        end
        return batch
    end
    batch = next_batch()
    while !isempty(batch)
        reading = Threads.@spawn next_batch()
        f(batch)
        batch = fetch(reading)
    end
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
    search_dna(hmm, sequences; kws...)

Search nucleic `sequences`, of any length, for matches to a nucleic profile HMM, as `nhmmer`
does. Returns a [`DNASearchResult`](@ref): a vector of the [`Hit`](@ref)s, best first. With a
vector of models, returns a vector of results, and `search_dna(f, hmms, sequences; kws...)`
calls `f(result)` for each model in turn.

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
- `seed=42`: seeds the sampling that separates overlapping hits; 0 picks an arbitrary seed.
- `threads`: number of threads to use.
"""
function search_dna(hmms::AbstractVector{ProfileHMM}, sequences; kws...)
    results = DNASearchResult[]
    search_dna(r -> push!(results, r), hmms, sequences; kws...)
    return results
end
search_dna(hmm::ProfileHMM, sequences; kws...) = only(search_dna([hmm], sequences; kws...))

function search_dna(f, hmms, sequences; threads::Integer=Threads.nthreads(), kws...)
    options = DNAOptions(; kws...)
    for batch in Iterators.partition(hmms, 64)
        prepared = [nucleic_model(hmm, options) for hmm in batch]
        foreach(f, search_dna_batch(prepared, sequences, options, max(1, Int(threads))))
    end
    return nothing
end

"Check that `hmm` can be used to search DNA, and set the maximum length of hits."
function nucleic_model(hmm::ProfileHMM, options::DNAOptions)
    isnucleic(hmm.abc) || fail("Invalid alphabet type in query ", hmm.name, ". Expect DNA or RNA.")
    isnothing(hmm.evparam) && fail("model ", hmm.name, " is not calibrated")
    options.search.cutoffs === :none || model_cutoffs(hmm, options.search)
    (; w_length, w_beta) = options
    max_length = !isnothing(w_length) ? w_length :
        something(w_beta, 0) > 0 ? maximum_length(hmm, w_beta) :
        hmm.max_length < 0 ? maximum_length(hmm) : hmm.max_length
    if max_length != hmm.max_length
        hmm = shallow_copy(hmm)
        hmm.max_length = max_length
    end
    return hmm
end

"A file or `IO` with the database, of the given format."
struct DNATargets
    input::Input
    format::Union{AbstractString,Symbol,Nothing}
end
DNATargets(input::Input; format=nothing) = DNATargets(input, format)

sequence_source(input::Input, abc::Alphabet) = sequence_source(DNATargets(input), abc)
sequence_source(targets::DNATargets, abc::Alphabet) = SequenceReader(targets.input; targets.format, abc)
sequence_source(sequences, ::Alphabet) = sequences

function search_dna_batch(hmms, sequences, options::DNAOptions, threads::Int)
    abc = first(hmms).abc
    models = [LongTargetProfile(hmm, Background(abc)) for hmm in hmms]
    hits = [Hit[] for _ in hmms]
    counts = [SearchCounts() for _ in hmms]
    seconds = zeros(length(hmms))
    pool = Channel{Any}(threads)
    foreach(_ -> put!(pool, (Workspace(options.search.seed), LongTargetState.(models))), 1:threads)
    started = time()
    offset = 0
    each_batch(sequence_source(sequences, abc), abc, threads) do seqs
        jobs = dna_jobs(seqs)
        results = Vector{Any}(undef, length(jobs))
        parallel_foreach(() -> take!(pool), length(jobs), threads; finish=s -> put!(pool, s)) do (ws, states), j
            results[j] = [search_chunks(ws, st, seqs, jobs[j], offset, options) for st in states]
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
    return hits, counts, (time_ns() - started) / 1e9
end
