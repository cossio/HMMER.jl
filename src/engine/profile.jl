# Search profiles: log-odds scores of a model, striped for the vectorized kernels.
#
# The kernels follow Farrar's striped layout: a model of M nodes is folded into Q segments,
# and lane z of vector q (both 0-based) holds node z * Q + q + 1. The integer filters give
# the same scores at any vector width, so they use whatever suits the platform. The
# floating point kernels always use four lanes, as HMMER does, because rounding depends on
# the order of summation.

const BYTE_LANES = Sys.ARCH === :x86_64 ? 32 : 16
const WORD_LANES = BYTE_LANES ÷ 2
const VecB = Vec{BYTE_LANES, UInt8}
const VecS = Vec{BYTE_LANES, Int8}
const VecW = Vec{WORD_LANES, Int16}
const VecF = Vec{4, Float32}

# SIMD has these functions, but not in its public API. They compile to the same single instructions.
"`a + b`, limited to the range of the type."
@inline add_saturate(a::V, b::V) where {V <: Vec{<:Any, <:Unsigned}} = a + min(b, ~a)
@inline add_saturate(a::V, b::V) where {V <: Vec{<:Any, <:Signed}} = saturating(+, a, b)
"`a - b`, limited to the range of the type."
@inline sub_saturate(a::V, b::V) where {V <: Vec{<:Any, <:Unsigned}} = max(a, b) - b
@inline sub_saturate(a::V, b::V) where {V <: Vec{<:Any, <:Signed}} = saturating(-, a, b)
@inline function saturating(op, a::Vec{W, T}, b::Vec{W, T}) where {W, T <: Signed}
    Wide = Vec{W, widen(T)}
    return Vec{W, T}(max(min(op(Wide(a), Wide(b)), Wide(typemax(T))), Wide(typemin(T))))
end

nsegments(M, lanes) = max(2, (M - 1) ÷ lanes + 1)

# Order of the striped transition scores into (B, M, I, D) or out of (M, I) a node
const T_BM, T_MM, T_IM, T_DM, T_MD, T_MI, T_II, T_DD = 0, 1, 2, 3, 4, 5, 6, 7

"Log-odds scores, in nats. `tsc[t + 1, k + 1]` is transition `t` at node `k`."
struct LogOdds
    M::Int
    abc::Alphabet
    tsc::Matrix{Float32}     # BM is stored off by one: entry [T_BM + 1, k] is B->M_k
    msc::Matrix{Float32}     # [digital code + 1, node]
end

function LogOdds(hmm::ProfileHMM, bg::Background; islocal::Bool = true)
    M = hmm.M
    abc = hmm.abc
    tsc = fill(-Inf32, 8, M + 1)
    Z = 0.0f0
    if islocal # entry with probability proportional to occupancy
        occ, _ = occupancy(hmm)
        for k in 1:M
            Z += occ[k + 1] * Float32(M - k + 1)
        end
        for k in 1:M
            tsc[T_BM + 1, k] = log32(occ[k + 1] / Z)
        end
    else # entry through deletions from the first node
        t = hmm.transitions
        Z = Float32(log(Float64(t[MD, 1])))
        tsc[T_BM + 1, 1] = log(1.0 - t[MD, 1])
        for k in 1:(M - 1)
            tsc[T_BM + 1, k + 1] = Z + log(Float64(t[DM, k + 1]))
            Z = Float32(Z + log(Float64(t[DD, k + 1])))
        end
    end
    for k in 1:(M - 1)
        for (t, h) in ((T_MM, MM), (T_MI, MI), (T_MD, MD), (T_IM, IM), (T_II, II), (T_DM, DM), (T_DD, DD))
            tsc[t + 1, k + 1] = log32(hmm.transitions[h, k + 1])
        end
    end
    msc = fill(-Inf32, abc.Kp, M)
    for k in 1:M
        for x in 1:(abc.K)
            msc[x, k] = log(Float64(hmm.match[x, k + 1]) / bg.f[x])
        end
        expect_scores!(view(msc, :, k), abc, bg.f)
    end
    return LogOdds(M, abc, tsc, msc)
end

round_away(x::Float32) = round(x, RoundNearestTiesAway)

const SCALE_B = Float32(3.0 / LOG2)        # MSV scores are in units of 1/3 bit
const BASE_B = 190
const SCALE_W = Float32(500.0 / LOG2)      # Viterbi scores are in units of 1/500 bit
const BASE_W = 12000

function unbiased_byte(sc::Float32)
    x = -round_away(SCALE_B * sc)
    return x > 255 ? 0xff : unsafe_trunc(Int32, x) % UInt8
end
function biased_byte(sc::Float32, bias::Int)
    x = -round_away(SCALE_B * sc)
    return x > 255 - bias ? 0xff : (unsafe_trunc(Int32, x) + bias) % UInt8
end
function word(sc::Float32)
    x = round_away(SCALE_W * sc)
    return x >= 32767 ? typemax(Int16) : x <= -32768 ? typemin(Int16) : unsafe_trunc(Int16, x)
end

"The approximation of `exp` that HMMER uses to make odds ratios (Easel's `esl_sse_expf`)."
function approx_exp(x::Float32)
    x > 88.3762626647949f0 && return Inf32
    x <= -88.3762626647949f0 && return 0.0f0
    isnan(x) && return x
    fx = x * Float32(LOG2R) + 0.5f0
    tmp = Float32(unsafe_trunc(Int32, fx))
    fx = tmp - (tmp > fx ? 1.0f0 : 0.0f0)
    k = unsafe_trunc(Int32, fx)
    tmp = fx * 0.693359375f0
    z = fx * -2.1219444f-4
    x -= tmp
    x -= z
    z = x * x
    y = 1.98756915f-4 * x
    y = (y + 1.3981999507f-3) * x
    y = (y + 8.3334519073f-3) * x
    y = (y + 4.1665795894f-2) * x
    y = (y + 1.6666665459f-1) * x
    y = (y + 5.0000001201f-1) * z
    y = y + x
    y = y + 1.0f0
    return y * reinterpret(Float32, (k + Int32(127)) << 23)
end

"""
A model prepared for searching. It does not depend on the target, so threads can share it;
the parameters that depend on the length of the target are in [`LengthModel`](@ref).
"""
Base.@kwdef struct SearchProfile
    hmm::ProfileHMM
    M::Int = hmm.M
    abc::Alphabet = hmm.abc
    evparam::NTuple{6, Float32}
    composition::Vector{Float32} = hmm.composition::Vector{Float32}
    logodds::Union{LogOdds, Nothing} = nothing # not known if the model is from a pressed database, nor the tables of SSV and MSV
    # SSV: one diagonal per lane; see `filters.jl`
    ssv_bands::Int = 0
    ssv_scores::Vector{Int8} = Int8[]
    # MSV: unsigned bytes
    bias_b::Int
    tbm_b::Int
    tec_b::Int
    msv_scores::Vector{UInt8} = UInt8[]
    # Viterbi filter: words
    vit_scores::Vector{Int16}
    vit_transitions::Vector{Int16}
    ddbound_w::Int
    # Forward: odds ratios
    fwd_odds::Vector{Float32}
    fwd_transitions::Vector{Float32}
end

function SearchProfile(hmm::ProfileHMM, bg::Background)
    hmm = with_defaults(hmm)
    logodds = LogOdds(hmm, bg)
    bias_b, tbm_b, tec_b, costs = byte_scores(logodds)
    ssv_bands, ssv_scores = ssv_table(costs, bias_b)
    vit_scores, vit_transitions, ddbound_w = viterbi_tables(logodds, WORD_LANES)
    fwd_odds, fwd_transitions = forward_tables(logodds)
    return SearchProfile(;
        hmm, evparam = something(hmm.evparam, ntuple(_ -> NaN32, 6)), logodds,
        ssv_bands, ssv_scores, bias_b, tbm_b, tec_b, msv_scores = stripe(costs, BYTE_LANES, 0xff),
        vit_scores, vit_transitions, ddbound_w, fwd_odds, fwd_transitions,
    )
end

"The model with the optional annotation that searches need."
function with_defaults(hmm::ProfileHMM)
    isnothing(hmm.composition) && (hmm = set_composition!(with_fields(hmm)))
    isnothing(hmm.consensus) && (hmm = set_consensus!(with_fields(hmm)))
    return hmm
end

"Scores of the MSV filter: the offset to make them positive, costs of B->M and E->C, and match costs."
function byte_scores(lo::LogOdds)
    M = lo.M
    bias = Int(unbiased_byte(Float32(-1.0 * max(0.0f0, maximum(view(lo.msc, 1:(lo.abc.K), :))))))
    tbm = Int(unbiased_byte(log32(2.0f0 / (Float32(M) * Float32(M + 1)))))
    tec = Int(unbiased_byte(log32(0.5f0)))
    return bias, tbm, tec, biased_byte.(lo.msc, bias)
end

"Lay out emission scores, `[residue + 1, node]`, in vectors of `W` lanes: first by residue, then by segment."
function stripe(scores::Matrix{T}, W::Int, padding::T) where {T}
    Kp, M = size(scores)
    Q = nsegments(M, W)
    out = fill(padding, W, Q, Kp)
    for x in 1:Kp, k in 1:M
        out[(k - 1) ÷ Q + 1, (k - 1) % Q + 1, x] = scores[x, k]
    end
    return vec(out)
end

"Emissions, transitions, and a bound on the scores of D->D paths for the Viterbi filter."
function viterbi_tables(lo::LogOdds, W::Int)
    M, tsc = lo.M, lo.tsc
    Q = nsegments(M, W)
    transitions = fill(typemin(Int16), W, 8Q)
    stripe_transitions!(transitions, tsc, M, Q) do t, sc
        min(word(sc), t == T_II ? Int16(-1) : t == T_DD ? typemax(Int16) : Int16(0))
    end
    ddbound = -32768
    for k in 2:(M - 2)
        dd = Int(word(tsc[T_DD + 1, k + 1])) + word(tsc[T_DM + 1, k + 2]) - word(tsc[T_BM + 1, k + 2])
        ddbound = max(ddbound, dd)
    end
    return stripe(word.(lo.msc), W, typemin(Int16)), vec(transitions), ddbound
end

"Odds ratios of emissions and transitions."
function forward_tables(lo::LogOdds)
    Q = nsegments(lo.M, 4)
    transitions = zeros(Float32, 4, 8Q)
    stripe_transitions!((_, sc) -> approx_exp(sc), transitions, lo.tsc, lo.M, Q)
    return stripe(approx_exp.(lo.msc), 4, 0.0f0), vec(transitions)
end

"""
Lay out transitions as the kernels read them: seven vectors per segment (BM MM IM DM MD MI
II), where those into a match state are stored at the destination node; then all DD.
"""
function stripe_transitions!(f, out::Matrix, tsc::Matrix{Float32}, M::Int, Q::Int)
    for k in 1:M
        q, z = (k - 1) % Q, (k - 1) ÷ Q + 1
        for t in T_BM:T_DM # from node k - 1; BM is always stored off by one
            out[z, 7q + t + 1] = f(t, tsc[t + 1, k])
        end
        k == M && continue
        for t in T_MD:T_II
            out[z, 7q + t + 1] = f(t, tsc[t + 1, k + 1])
        end
        out[z, 7Q + q + 1] = f(T_DD, tsc[T_DD + 1, k + 1])
    end
    return out
end

"The part of the model that depends on the target length `L` and on allowing several hits."
struct LengthModel
    L::Int
    multihit::Bool
    loop::Float32     # N->N, J->J, C->C
    move::Float32     # N->B, J->B, C->T
    e_loop::Float32   # E->J
    e_move::Float32   # E->C
    tjb_b::Int
    move_w::Int
end

function LengthModel(L::Integer, multihit::Bool = true)
    nj = multihit ? 1.0f0 : 0.0f0
    move = (2.0f0 + nj) / (Float32(L) + 2.0f0 + nj)
    return LengthModel(
        L, multihit, 1.0f0 - move, move, multihit ? 0.5f0 : 0.0f0, multihit ? 0.5f0 : 1.0f0,
        unbiased_byte(log32(3.0f0 / Float32(L + 3))), word(log32(move)),
    )
end

"""
Run `f` with subnormal numbers flushed to zero, as the kernels require. The mode belongs to
the thread, so `f` must not yield.
"""
function with_flush_to_zero(f)
    old = get_zero_subnormals()
    set_zero_subnormals(true)
    try
        return f()
    finally
        set_zero_subnormals(old)
    end
end
