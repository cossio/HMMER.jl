# Comparing one sequence to one model through a cascade of filters.

const LOGSUM_TABLE = Float32[log(1.0 + exp(-i / 1000.0)) for i in 0:15999]

"`log(exp(a) + exp(b))`, from HMMER's lookup table."
function fast_logsum(a::Float32, b::Float32)
    hi, lo = a > b ? (a, b) : (b, a)
    # not true either if both are -Inf, as the difference is NaN
    hi - lo < 15.7f0 || return hi
    return hi + @inbounds LOGSUM_TABLE[unsafe_trunc(Int, (hi - lo) * 1000f0) + 1]
end

"Thresholds of a search. E-values are for `Z` targets, or as many as there are if `nothing`."
Base.@kwdef struct SearchOptions
    E::Float64 = 10.0
    domE::Float64 = 10.0
    incE::Float64 = 0.01
    incdomE::Float64 = 0.01
    Z::Union{Float64,Nothing} = nothing
end

"How many targets were compared, and passed each filter."
mutable struct SearchCounts
    sequences::Int
    residues::Int
    msv::Int
    bias::Int
    viterbi::Int
    forward::Int
end
SearchCounts() = SearchCounts(0, 0, 0, 0, 0, 0)
function add!(a::SearchCounts, b::SearchCounts)
    for f in fieldnames(SearchCounts)
        setfield!(a, f, getfield(a, f) + getfield(b, f))
    end
    return a
end

const MSV_THRESHOLD = 0.02
const VITERBI_THRESHOLD = 1e-3
const FORWARD_THRESHOLD = 1e-5
const MAX_TARGET_LENGTH = 100_000

"Whether a P-value is good enough given that at least `index` targets are compared."
may_report(log_pvalue, index, options) = exp(log_pvalue) * something(options.Z, Float64(index)) <= options.E

"""
    Hit

A target sequence that matches the model. `score` and `bias` (the correction for biased
composition that `score` includes) are in bits. `domains` has all [`Domain`](@ref)s found, and
`best_domain` is the index of the best one. `included` hits satisfy the inclusion threshold.
"""
mutable struct Hit
    index::Int                  # number of the sequence in the database
    name::String
    acc::String
    desc::String
    seq_length::Int
    score::Float32
    bias::Float32
    log_pvalue::Float64
    evalue::Float64
    best_domain::Int
    expected_domains::Float32
    nregions::Int
    nclustered::Int
    noverlaps::Int
    nenvelopes::Int
    domains::Vector{Domain}
    reported::Bool
    included::Bool
end

"""
    compare!(ws, p, bg, sq, index, options, counts) -> Hit or nothing

Compare `sq`, sequence number `index` of (this part of) the database, to the model `p`. `bg`
must be set up with [`set_filter!`](@ref) for this model. Call with subnormals flushed to zero.
"""
function compare!(ws::Workspace, p::SearchProfile, bg::Background, sq::Sequence, index::Int, options::SearchOptions, counts::SearchCounts)
    dsq = sq.residues
    L = length(dsq)
    counts.sequences += 1
    counts.residues += L
    L == 0 && return nothing
    L > MAX_TARGET_LENGTH && fail("target sequence ", sq.name, " is longer than ", MAX_TARGET_LENGTH, " residues")
    msv_mu, msv_lambda, vit_mu, vit_lambda, fwd_tau, fwd_lambda = p.evparam
    lm = LengthModel(L)
    set_length!(bg, L)
    null_sc = null_score(bg, L)
    bits(sc::Float32) = Float32(sc / LOG2)
    GC.@preserve dsq begin
        x = pointer(dsq)
        msv_sc = msv_score(p, lm, ws.bytes, x, L)
        gumbel_surv(bits(msv_sc - null_sc), msv_mu, msv_lambda) > MSV_THRESHOLD && return nothing
        counts.msv += 1
        filter_sc = filter_score(bg, dsq)
        pvalue = gumbel_surv(bits(msv_sc - filter_sc), msv_mu, msv_lambda)
        pvalue > MSV_THRESHOLD && return nothing
        counts.bias += 1
        if pvalue > VITERBI_THRESHOLD
            sc = viterbi_score(p, lm, ws.words, x, L)
            gumbel_surv(bits(sc - filter_sc), vit_mu, vit_lambda) > VITERBI_THRESHOLD && return nothing
        end
        counts.viterbi += 1
        fwd_sc = forward!(ws.fwd_parser, p, lm, x, L, Val(false))
        exp_surv(bits(fwd_sc - filter_sc), fwd_tau, fwd_lambda) > FORWARD_THRESHOLD && return nothing
        counts.forward += 1
        backward!(ws.bck_parser, ws.fwd_parser, p, lm, x, L, Val(false))
    end
    found = find_domains!(ws, p, lm, sq)
    isnothing(found) && return nothing
    domains = found.domains
    isempty(domains) && return nothing

    log_omega = log(Float64(bg.omega))
    correction(total::Float32) = fast_logsum(0f0, Float32(log_omega + total))
    log_pvalue(score::Float32) = Float64(exp_logsurv(score, Float64(fwd_tau), Float64(fwd_lambda)))
    flank = log(Float64(Float32(L) / Float32(L + 3))) # cost of each residue outside domains

    # the score of the whole sequence
    seq_bias = correction(kahan_sum(ws.null2_scores))
    raw = bits(fwd_sc - null_sc)
    score = bits(fwd_sc - (null_sc + seq_bias))
    # or of its good domains together, if better
    total = correct = 0f0
    covered = 0
    for d in domains
        if d.envelope_score - d.correction > 0
            total += d.envelope_score
            covered += d.env_to - d.env_from + 1
            correct += d.correction
        end
    end
    total = Float32(total + (L - covered) * flank)
    total_score = bits(total - (null_sc + correction(correct)))
    if covered > 0 && total_score > score
        score = total_score
        raw = bits(total - null_sc)
    end
    lnp = log_pvalue(score)
    # E-values can only grow as more targets are seen, so most sequences can be left out now
    may_report(lnp, index, options) || return nothing

    best = 1
    for (n, d) in enumerate(domains)
        sc = Float32(d.envelope_score + (L - (d.env_to - d.env_from + 1)) * flank)
        bias = correction(d.correction)
        d.score = bits(sc - (null_sc + bias))
        d.bias = bias * LOG2R
        d.log_pvalue = log_pvalue(d.score)
        d.score > domains[best].score && (best = n)
    end
    return Hit(
        index, sq.name, sq.acc, sq.desc, L, score, raw - score, lnp, 0.0, best, found.expected,
        found.nregions, found.nclustered, found.noverlaps, found.nenvelopes, domains, false, false,
    )
end

"""
    SearchResult

The outcome of comparing a profile HMM to a set of sequences: a vector of the [`Hit`](@ref)s
that satisfy the reporting threshold, best first. The field `hmm` is the model, `Z` the number
of sequences, and `counts` how many of them passed each stage of the search.

`MSA(result)` aligns the significant hits to the model. Use [`write_results`](@ref),
[`write_target_table`](@ref) and [`write_domain_table`](@ref) to print it as `hmmsearch` does.
"""
struct SearchResult <: AbstractVector{Hit}
    hmm::ProfileHMM
    hits::Vector{Hit}           # reported ones
    counts::SearchCounts
    Z::Float64
    domZ::Float64
    options::SearchOptions
    name_width::Int             # HMMER sizes columns before it applies the final threshold
    acc_width::Int
    cpu_seconds::Float64
    elapsed_seconds::Float64
end
Base.size(r::SearchResult) = size(r.hits)
Base.getindex(r::SearchResult, i::Int) = r.hits[i]

Base.show(io::IO, h::Hit) = @printf(
    io, "Hit(%s, E-value %.2g, %.1f bits, %d domain%s)", repr(h.name), h.evalue, h.score,
    length(h.domains), length(h.domains) == 1 ? "" : "s",
)
Base.show(io::IO, d::Domain) = @printf(
    io, "Domain(residues %d-%d, nodes %d-%d, %.1f bits)",
    d.alignment.seq_from, d.alignment.seq_to, d.alignment.hmm_from, d.alignment.hmm_to, d.score,
)

"`exp(log_pvalue) * n`. Like HMMER, treats numbers below the normal range as zero."
function evalue(log_pvalue::Float64, n::Float64)
    p = exp(log_pvalue)
    e = p * n
    return p < floatmin(Float64) || e < floatmin(Float64) ? 0.0 : e
end

function SearchResult(hmm::ProfileHMM, hits::Vector{Hit}, counts::SearchCounts, options::SearchOptions, cpu_seconds, elapsed_seconds)
    Z = something(options.Z, Float64(counts.sequences))
    hits = filter(h -> may_report(h.log_pvalue, h.index, options), hits)
    name_width = maximum(h -> ncodeunits(h.name), hits; init=0)
    acc_width = maximum(h -> ncodeunits(h.acc), hits; init=0)
    function before(a, b)
        a.log_pvalue == b.log_pvalue || return a.log_pvalue < b.log_pvalue
        a.name == b.name || return a.name < b.name
        x, y = first(a.domains).alignment.seq_from, first(b.domains).alignment.seq_from
        return x == y ? a.index < b.index : x < y
    end
    sort!(hits; lt=before)
    for h in hits
        h.evalue = evalue(h.log_pvalue, Z)
        h.reported = h.evalue <= options.E
        h.included = h.reported && h.evalue <= options.incE
    end
    filter!(h -> h.reported, hits)
    domZ = Float64(length(hits))
    for h in hits
        for d in h.domains
            d.c_evalue = evalue(d.log_pvalue, domZ)
            d.i_evalue = evalue(d.log_pvalue, Z)
            d.reported = d.c_evalue <= options.domE
            d.included = h.included && d.c_evalue <= options.incdomE
        end
        h.noverlaps > 0 && drop_duplicate_domains!(h.domains)
    end
    return SearchResult(hmm, hits, counts, Z, domZ, options, name_width, acc_width, cpu_seconds, elapsed_seconds)
end

"Overlapping envelopes can lead to the same alignment; report only the best of those."
function drop_duplicate_domains!(domains::Vector{Domain})
    for a in eachindex(domains), b in (a + 1):length(domains)
        x, y = domains[a], domains[b]
        x.alignment.seq_from == y.alignment.seq_from && x.alignment.seq_to == y.alignment.seq_to || continue
        worse = x.score >= y.score ? y : x
        worse.reported = worse.included = false
    end
    return domains
end
