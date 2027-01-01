# Comparing one sequence to one model through a cascade of filters.

const LOGSUM_TABLE = Float32[log(1.0 + exp(-i / 1000.0)) for i in 0:15999]

"`log(exp(a) + exp(b))`, from HMMER's lookup table."
function fast_logsum(a::Float32, b::Float32)
    hi, lo = a > b ? (a, b) : (b, a)
    # not true either if both are -Inf, as the difference is NaN
    hi - lo < 15.7f0 || return hi
    return hi + @inbounds LOGSUM_TABLE[unsafe_trunc(Int, (hi - lo) * 1000f0) + 1]
end

const DEFAULT_E = 10.0      # thresholds to report, for targets and domains
const DEFAULT_INCE = 0.01   # thresholds to include
const MSV_THRESHOLD = 0.02
const VITERBI_THRESHOLD = 1e-3
const FORWARD_THRESHOLD = 1e-5
const MAX_TARGET_LENGTH = 100_000

"""
Options of a search. The constructor takes keyword arguments named like the options of the
HMMER programs; see [`search`](@ref).

Each threshold on a score, if not `nothing`, replaces the one on the E-value. `cutoffs` is the
set of thresholds of the models to use instead: `:ga`, `:nc`, `:tc` or `:none`. E-values are for
`Z` targets and `domZ` significant ones, or as many as there are if `nothing`.
"""
struct SearchOptions
    E::Float64
    T::Union{Float64,Nothing}
    domE::Float64
    domT::Union{Float64,Nothing}
    incE::Float64
    incT::Union{Float64,Nothing}
    incdomE::Float64
    incdomT::Union{Float64,Nothing}
    cutoffs::Symbol
    Z::Union{Float64,Nothing}
    domZ::Union{Float64,Nothing}
    # P-values to pass the filters
    F1::Float64
    F2::Float64
    F3::Float64
    bias_filter::Bool
    null2::Bool                 # whether scores are corrected for biased composition
    seed::Int
end

function SearchOptions(;
    E=nothing, T=nothing, domE=nothing, domT=nothing, incE=nothing, incT=nothing, incdomE=nothing, incdomT=nothing,
    cut_ga::Bool=false, cut_nc::Bool=false, cut_tc::Bool=false, Z=nothing, domZ=nothing,
    max::Bool=false, F1=nothing, F2=nothing, F3=nothing, nobias::Bool=false, nonull2::Bool=false, seed::Integer=42,
)
    exclusive(options) = count(x -> !(isnothing(last(x)) || last(x) === false), options) <= 1 ||
        throw(ArgumentError("these options are mutually exclusive: " * join(map(first, options), ", ")))
    cuts = (:cut_ga => cut_ga, :cut_nc => cut_nc, :cut_tc => cut_tc)
    for thresholds in ((:E => E, :T => T), (:domE => domE, :domT => domT), (:incE => incE, :incT => incT), (:incdomE => incdomE, :incdomT => incdomT))
        exclusive((thresholds..., cuts...))
    end
    foreach(option -> exclusive((:max => max, option)), (:F1 => F1, :F2 => F2, :F3 => F3, :nobias => nobias))
    all(x -> isnothing(x) || x > 0, (E, domE, incE, incdomE, Z, domZ)) ||
        throw(ArgumentError("E-value thresholds, Z and domZ must be positive"))
    0 <= seed <= typemax(Int32) || throw(ArgumentError("seed must be between 0 and $(typemax(Int32))"))
    pass(F, default) = max ? 1.0 : min(1.0, something(F, default))
    return SearchOptions(
        something(E, DEFAULT_E), T, something(domE, DEFAULT_E), domT,
        something(incE, DEFAULT_INCE), incT, something(incdomE, DEFAULT_INCE), incdomT,
        cut_ga ? :ga : cut_nc ? :nc : cut_tc ? :tc : :none, Z, domZ,
        pass(F1, MSV_THRESHOLD), pass(F2, VITERBI_THRESHOLD), pass(F3, FORWARD_THRESHOLD),
        !(max || nobias), !nonull2, seed,
    )
end

"The thresholds of a model that `options` ask for: scores of the target and of each domain."
function model_cutoffs(hmm::ProfileHMM, options::SearchOptions)
    cutoffs = getfield(hmm, options.cutoffs)::Union{NTuple{2,Float32},Nothing}
    isnothing(cutoffs) && fail(uppercase(String(options.cutoffs)), " bit thresholds unavailable on model ", hmm.name)
    return cutoffs
end

"Sizes of what was compared, and how many targets passed each filter."
Base.@kwdef mutable struct SearchCounts
    sequences::Int = 0
    residues::Int = 0
    models::Int = 0
    nodes::Int = 0
    msv::Int = 0
    bias::Int = 0
    viterbi::Int = 0
    forward::Int = 0
end
function add!(a::SearchCounts, b::SearchCounts)
    for f in fieldnames(SearchCounts)
        setfield!(a, f, getfield(a, f) + getfield(b, f))
    end
    return a
end

"""
Whether a target is good enough to report, given that at least `index` targets are compared.
With thresholds of the models, [`compare!`](@ref) has already decided.
"""
function may_report(score, log_pvalue, index, options::SearchOptions)
    options.cutoffs === :none || return true
    isnothing(options.T) || return score >= options.T
    return exp(log_pvalue) * something(options.Z, Float64(index)) <= options.E
end

"""
    Hit

A target (a sequence, or a model if it was searched with a sequence) that matches the query.
`score` and `bias` (the correction for biased composition that `score` includes) are in bits. `domains` has all [`Domain`](@ref)s found, and
`best_domain` is the index of the best one. `included` hits satisfy the inclusion threshold.
"""
Base.@kwdef mutable struct Hit
    index::Int                  # number of the target in the database
    name::String
    acc::String
    desc::String
    score::Float32
    bias::Float32
    log_pvalue::Float64
    evalue::Float64 = 0         # known at the end of the search
    best_domain::Int = 1
    expected_domains::Float32 = 1
    nregions::Int = 1
    nclustered::Int = 0
    noverlaps::Int = 0
    nenvelopes::Int = 1
    domains::Vector{Domain}
    reported::Bool = false
    included::Bool = false
end

"""
    compare!(ws, p, bg, sq, index, options, counts) -> Hit or nothing

Compare `sq`, sequence number `index` of (this part of) the database, to the model `p`. `bg`
must be set up with [`set_filter!`](@ref) for this model. Call with subnormals flushed to zero.
"""
function compare!(ws::Workspace, p::SearchProfile, bg::Background, sq::Sequence, index::Int, options::SearchOptions, counts::SearchCounts)
    dsq = sq.residues
    L = length(dsq)
    L == 0 && return nothing
    L > MAX_TARGET_LENGTH && fail("target sequence ", sq.name, " is longer than ", MAX_TARGET_LENGTH, " residues")
    lm = LengthModel(L)
    set_length!(bg, L)
    null_sc = null_score(bg, L)
    msv_sc = GC.@preserve dsq msv_score(p, lm, ws.bytes, pointer(dsq), L)
    passes_msv(p, msv_sc, null_sc, options) || return nothing
    counts.msv += 1
    return compare_rest!(ws, p, bg, lm, sq, msv_sc, null_sc, index, options, counts)
end

bits(sc::Float32) = Float32(sc / LOG2)
msv_pvalue(p, sc::Float32) = gumbel_surv(bits(sc), p.evparam[1], p.evparam[2])
"Whether a target passes the MSV filter, before the correction for biased composition."
passes_msv(p, msv_sc::Float32, null_sc::Float32, options::SearchOptions) = !(msv_pvalue(p, msv_sc - null_sc) > options.F1)

"The part of [`compare!`](@ref) that only the targets that pass the MSV filter need."
function compare_rest!(ws::Workspace, p::SearchProfile, bg::Background, lm::LengthModel, sq::Sequence, msv_sc::Float32, null_sc::Float32, index::Int, options::SearchOptions, counts::SearchCounts)
    dsq = sq.residues
    L = length(dsq)
    _, _, vit_mu, vit_lambda, fwd_tau, fwd_lambda = p.evparam
    GC.@preserve dsq begin
        x = pointer(dsq)
        filter_sc = options.bias_filter ? filter_score(bg, dsq) : null_sc
        pvalue = msv_pvalue(p, msv_sc - filter_sc)
        pvalue > options.F1 && return nothing
        counts.bias += 1
        target_cutoff, domain_cutoff = options.cutoffs === :none ? (nothing, nothing) : model_cutoffs(p.hmm, options)
        if pvalue > options.F2
            sc = viterbi_score(p, lm, ws.words, x, L)
            gumbel_surv(bits(sc - filter_sc), vit_mu, vit_lambda) > options.F2 && return nothing
        end
        counts.viterbi += 1
        fwd_sc = forward!(ws.fwd_parser, p, lm, x, L, Val(false))
        exp_surv(bits(fwd_sc - filter_sc), fwd_tau, fwd_lambda) > options.F3 && return nothing
        counts.forward += 1
        backward!(ws.bck_parser, ws.fwd_parser, p, lm, x, L, Val(false))
    end
    found = find_domains!(ws, p, lm, sq)
    isnothing(found) && return nothing
    domains = found.domains
    isempty(domains) && return nothing

    log_omega = log(Float64(bg.omega))
    correction(total::Float32) = options.null2 ? fast_logsum(0f0, Float32(log_omega + total)) : 0f0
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
        if d.envelope_score - (options.null2 ? d.correction : 0f0) > 0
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
    # E-values can only grow as more targets are seen, so most can be left out now
    (isnothing(target_cutoff) ? may_report(score, lnp, index, options) : score >= target_cutoff) || return nothing

    best = 1
    for (n, d) in enumerate(domains)
        sc = Float32(d.envelope_score + (L - (d.env_to - d.env_from + 1)) * flank)
        bias = correction(d.correction)
        d.score = bits(sc - (null_sc + bias))
        d.bias = bias * LOG2R
        d.log_pvalue = log_pvalue(d.score)
        d.score > domains[best].score && (best = n)
        d.reported = d.included = !isnothing(domain_cutoff) && d.score >= domain_cutoff
    end
    passed = !isnothing(target_cutoff) # the thresholds of the model, if they are used
    return Hit(;
        index, sq.name, sq.acc, sq.desc, score, bias=raw - score, log_pvalue=lnp, best_domain=best, expected_domains=found.expected,
        found.nregions, found.nclustered, found.noverlaps, found.nenvelopes, domains, reported=passed, included=passed,
    )
end

"""
    SearchResult

The outcome of comparing a query to a set of targets, such as a profile HMM to sequences: a
vector of the [`Hit`](@ref)s that satisfy the reporting threshold, best first. The field `query`
is the [`ProfileHMM`](@ref) or [`Sequence`](@ref) used as a query, `Z` the number of targets, and
`counts` how many of them passed each stage of the search.

If the targets are sequences, `MSA(result)` aligns the significant hits to the model. Use
[`write_results`](@ref), [`write_target_table`](@ref), [`write_domain_table`](@ref) and
[`write_pfam_table`](@ref) to print the result as the HMMER programs do.
"""
struct SearchResult{Q<:Union{ProfileHMM,Sequence}} <: AbstractVector{Hit}
    query::Q
    scan::Bool                  # whether the targets are models
    hits::Vector{Hit}           # reported ones
    counts::SearchCounts
    Z::Float64
    domZ::Float64
    options::SearchOptions
    # HMMER sizes columns before it applies the final threshold
    name_width::Int
    acc_width::Int
    shown_width::Int            # of accessions, or names if there are none
    cpu_seconds::Float64
    elapsed_seconds::Float64
    # in an iterative search, the names of the targets that were included in the previous round
    previous::Union{Set{String},Nothing}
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

# HMMER sorts by score if that is how hits are included, and by P-value otherwise
sort_key(x::Union{Hit,Domain}, o::SearchOptions) = isnothing(o.incT) && o.cutoffs === :none ? -x.log_pvalue : Float64(x.score)

function SearchResult(query, hits::Vector{Hit}, counts::SearchCounts, options::SearchOptions, cpu_seconds, elapsed_seconds; scan::Bool=false, previous=nothing)
    Z = something(options.Z, Float64(scan ? counts.models : counts.sequences))
    hits = filter(h -> may_report(h.score, h.log_pvalue, h.index, options), hits)
    name_width = maximum(h -> ncodeunits(h.name), hits; init=0)
    acc_width = maximum(h -> ncodeunits(h.acc), hits; init=0)
    shown_width = maximum(h -> ncodeunits(shown_name(h, true)), hits; init=0)
    function before(a, b)
        x, y = sort_key(a, options), sort_key(b, options)
        x == y || return x > y
        a.name == b.name || return a.name < b.name
        x, y = first(a.domains).alignment.seq_from, first(b.domains).alignment.seq_from
        return x == y ? a.index < b.index : x < y
    end
    sort!(hits; lt=before)
    for h in hits
        h.evalue = evalue(h.log_pvalue, Z)
        options.cutoffs === :none || continue
        h.reported = isnothing(options.T) ? h.evalue <= options.E : h.score >= options.T
        h.included = h.reported && (isnothing(options.incT) ? h.evalue <= options.incE : h.score >= options.incT)
    end
    filter!(h -> h.reported, hits)
    domZ = something(options.domZ, Float64(length(hits)))
    for h in hits
        for d in h.domains
            d.c_evalue = evalue(d.log_pvalue, domZ)
            d.i_evalue = evalue(d.log_pvalue, Z)
            options.cutoffs === :none || continue
            d.reported = isnothing(options.domT) ? d.c_evalue <= options.domE : d.score >= options.domT
            d.included = h.included && (isnothing(options.incdomT) ? d.c_evalue <= options.incdomE : d.score >= options.incdomT)
        end
        h.noverlaps > 0 && drop_duplicate_domains!(h.domains)
    end
    return SearchResult(query, scan, hits, counts, Z, domZ, options, name_width, acc_width, shown_width, cpu_seconds, elapsed_seconds, previous)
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
