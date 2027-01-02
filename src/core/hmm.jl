# The core probability model: the "Plan 7" profile HMM.

# Rows of the transition matrix `t`.
const MM, MI, MD, IM, II, DM, DD = 1, 2, 3, 4, 5, 6, 7

"""
    ProfileHMM

A profile hidden Markov model, as built by [`build`](@ref) or read by [`read_hmm`](@ref).

Parameters are probabilities. Node `k` (`0 ≤ k ≤ M`) is column `k + 1` of
- `match`: match emissions, one row per canonical residue (node 0 is unused);
- `insert`: insert emissions;
- `transitions`: rows are M→M, M→I, M→D, I→M, I→I, D→M, D→D.

Annotation that is absent is `nothing`. `length(hmm)` is the number of match states `M`.
"""
Base.@kwdef mutable struct ProfileHMM
    M::Int
    abc::Alphabet
    transitions::Matrix{Float32} = zeros(Float32, 7, M + 1)
    match::Matrix{Float32} = zeros(Float32, abc.K, M + 1)
    insert::Matrix{Float32} = zeros(Float32, abc.K, M + 1)
    name::String = ""
    acc::Union{String, Nothing} = nothing
    desc::Union{String, Nothing} = nothing
    # one byte per match state
    rf::OptAnnotation = nothing
    mm::OptAnnotation = nothing
    consensus::OptAnnotation = nothing
    cs::OptAnnotation = nothing
    map::Union{Vector{Int}, Nothing} = nothing # alignment column of each match state
    comlog::Union{String, Nothing} = nothing
    date::Union{String, Nothing} = nothing
    nseq::Int = -1                            # -1 when unknown
    eff_nseq::Float32 = -1                    # -1 when unknown
    max_length::Int = -1                      # -1 when unknown
    checksum::Union{UInt32, Nothing} = nothing
    composition::Union{Vector{Float32}, Nothing} = nothing
    # MSV mu, lambda; Viterbi mu, lambda; Forward tau, lambda
    evparam::Union{NTuple{6, Float32}, Nothing} = nothing
    # Pfam score thresholds, (per-sequence, per-domain)
    ga::Union{NTuple{2, Float32}, Nothing} = nothing
    tc::Union{NTuple{2, Float32}, Nothing} = nothing
    nc::Union{NTuple{2, Float32}, Nothing} = nothing
end
ProfileHMM(M::Integer, abc::Alphabet; fields...) = ProfileHMM(; M, abc, fields...)

Base.length(hmm::ProfileHMM) = hmm.M
function Base.show(io::IO, hmm::ProfileHMM)
    return print(io, "ProfileHMM(", repr(hmm.name), ", ", hmm.M, " match states, ", alphabet_name(hmm.abc), ")")
end
alphabet_name(abc::Alphabet) = abc.type === :amino ? "amino" : String(abc.type)

"Whether the mask of the alignment that made the model covers match state `k`."
ismasked(hmm::ProfileHMM, k::Int) = (mm = hmm.mm; !isnothing(mm) && mm[k] == UInt8('m'))

"Expected use of each match state, and of each insert state (nodes 0 to M)."
function occupancy(hmm::ProfileHMM)
    t = hmm.transitions
    M = hmm.M
    mocc = zeros(Float32, M + 1)
    iocc = zeros(Float32, M + 1)
    mocc[2] = t[MI, 1] + t[MM, 1]
    for k in 2:M
        mocc[k + 1] = Float32(mocc[k] * (t[MM, k] + t[MI, k]) + (1.0 - mocc[k]) * t[DM, k])
    end
    iocc[1] = t[MI, 1] / t[IM, 1]
    for k in 1:M
        iocc[k + 1] = mocc[k + 1] * t[MI, k + 1] / t[IM, k + 1]
    end
    return mocc, iocc
end

function set_composition!(hmm::ProfileHMM)
    mocc, iocc = occupancy(hmm)
    compo = zeros(Float32, hmm.abc.K)
    compo .+= view(hmm.insert, :, 1) .* iocc[1]
    for k in 2:(hmm.M + 1)
        compo .+= view(hmm.match, :, k) .* mocc[k]
        compo .+= view(hmm.insert, :, k) .* iocc[k]
    end
    hmm.composition = normalize!(compo)
    return hmm
end

"Consensus residues; upper case where the emission probability is high."
function set_consensus!(hmm::ProfileHMM)
    threshold = hmm.abc.type === :amino ? 0.5f0 : 0.9f0
    hmm.consensus = map(1:hmm.M) do k
        p, x = findmax(view(hmm.match, :, k + 1))
        c = symbol(hmm.abc, x - 1)
        p >= threshold ? c : lowerbyte(c)
    end
    return hmm
end

"Average relative entropy of the match states, in bits per position."
function mean_match_relative_entropy(hmm::ProfileHMM, bg)
    kl = 0.0
    for k in 2:(hmm.M + 1)
        kl += relative_entropy(view(hmm.match, :, k), bg.f)
    end
    return kl / hmm.M
end

"""
Upper bound on the length of a sequence emitted by a nucleic model: all but a fraction
`threshold` of emissions are at most this long.
"""
function maximum_length(hmm::ProfileHMM, threshold::Float64 = 1.0e-7)
    M = hmm.M
    M == 1 && return 1
    t = hmm.transitions
    bound = max(M, min(20M, 100000))
    m, i, d = (zeros(Float64, M, 2) for _ in 1:3) # columns: previous and current length
    # length 1
    m[1, 1] = 1.0
    d[2, 1] = t[MD, 2]
    for k in 3:M
        d[k, 1] = t[DD, k] * d[k - 1, 1]
    end
    # length 2
    i[1, 2] = t[MI, 2] * m[1, 1]
    m[2, 2] = t[MM, 2] * m[1, 1]
    for k in 3:M
        m[k, 2] = t[DM, k] * d[k - 1, 1]
        d[k, 2] = t[MD, k] * m[k - 1, 2] + t[DD, k] * d[k - 1, 2]
    end
    psum = m[M, 1] + m[M, 2] + d[M, 1] + d[M, 2]
    cur = 1
    for len in 3:bound
        prev = 3 - cur
        m[1, cur] = d[1, cur] = 0.0
        i[1, cur] = t[II, 2] * i[1, prev]
        surv = 0.0 + i[1, cur]
        @inbounds for k in 2:M
            m[k, cur] = t[MM, k] * m[k - 1, prev] + t[DM, k] * d[k - 1, prev] + t[IM, k] * i[k - 1, prev]
            i[k, cur] = t[MI, k + 1] * m[k, prev] + t[II, k + 1] * i[k, prev]
            d[k, cur] = t[MD, k] * m[k - 1, cur] + t[DD, k] * d[k - 1, cur]
            surv += i[k, cur] + m[k, cur] * (1 - t[MD, k + 1]) + d[k, cur] * (1 - t[DD, k + 1])
        end
        surv += m[M, cur] * t[MD, M + 1] + d[M, cur] * t[DD, M + 1] - i[M, cur]
        psum += m[M, cur] + d[M, cur]
        surv /= surv + psum
        surv < threshold && return len
        cur = prev
    end
    return bound
end
