# Calibration of the score distributions, by scoring random sequences.

"Random i.i.d. residues with frequencies `f`."
function random_sequence!(dsq::Vector{UInt8}, rng::EaselRNG, f::Vector{Float32})
    total = 0.0
    for p in f
        total += p
    end
    cumulative = Vector{Float64}(undef, length(f))
    s = 0.0
    for (x, p) in enumerate(f)
        s += Float64(p)
        cumulative[x] = s / total
    end
    for i in eachindex(dsq)
        roll = rand_uniform(rng)
        x = 1
        @inbounds while roll >= cumulative[x]
            x += 1
        end
        dsq[i] = x - 1
    end
    return dsq
end

function random_scores(score, rng::EaselRNG, bg::Background, L::Integer, N::Integer)
    dsq = Vector{UInt8}(undef, L)
    lm = LengthModel(L)
    set_length!(bg, L)
    return map(1:N) do _
        random_sequence!(dsq, rng, bg.f)
        sc = GC.@preserve dsq score(lm, pointer(dsq), L)
        Float64(sc - null_score(bg, L)) / LOG2
    end
end

"""
Fit the parameters of the MSV, Viterbi and Forward score distributions of `hmm`, by scoring
random sequences: `EmN` of length `EmL` for MSV, `EvN` of length `EvL` for Viterbi, and `EfN`
of length `EfL` for Forward, whose exponential tail has mass `Eft`.
"""
function calibrate!(
        hmm::ProfileHMM, bg::Background; seed::Integer = 42, EmL::Integer = 200, EmN::Integer = 200,
        EvL::Integer = 200, EvN::Integer = 200, EfL::Integer = 100, EfN::Integer = 200, Eft::Real = 0.04
    )
    bg = copy(bg)
    rng = KnuthRNG(seed)
    lambda = calibrated_lambda(hmm, bg)
    p = SearchProfile(hmm, bg)
    msv_mu = calibrate_msv(rng, p, bg, EmL, EmN, lambda)
    vit_mu = calibrate_viterbi(rng, p, bg, EvL, EvN, lambda)
    tau = calibrate_forward(rng, p, bg, EfL, EfN, lambda, Eft)
    hmm.evparam = (msv_mu, lambda, vit_mu, lambda, tau, lambda)
    return hmm
end

"Slope of the score distributions, corrected for edge effects."
calibrated_lambda(hmm::ProfileHMM, bg::Background) = LOG2 + 1.44 / (hmm.M * mean_match_relative_entropy(hmm, bg))

"Location of the distribution of MSV scores."
function calibrate_msv(rng::EaselRNG, p::SearchProfile, bg::Background, L::Integer, N::Integer, lambda)
    dp = UInt8[]
    highest = Float32((255 - BASE_B) / SCALE_B)
    scores = with_flush_to_zero() do
        random_scores((lm, dsq, L) -> min(msv_score(p, lm, dp, dsq, L), highest), rng, bg, L, N)
    end
    return gumbel_fit_mu(scores, lambda)
end

"Location of the distribution of Viterbi scores."
function calibrate_viterbi(rng::EaselRNG, p::SearchProfile, bg::Background, L::Integer, N::Integer, lambda)
    dp = Int16[]
    highest = Float32((32767.0 - BASE_W) / SCALE_W)
    scores = with_flush_to_zero() do
        random_scores((lm, dsq, L) -> min(viterbi_score(p, lm, dp, dsq, L), highest), rng, bg, L, N)
    end
    return gumbel_fit_mu(scores, lambda)
end

"Location of the exponential tail of the distribution of Forward scores, of mass `tailp`."
function calibrate_forward(rng::EaselRNG, p::SearchProfile, bg::Background, L::Integer, N::Integer, lambda, tailp::Real)
    ox = DPMatrix()
    scores = with_flush_to_zero() do
        random_scores((lm, dsq, L) -> forward!(ox, p, lm, dsq, L, Val(false)), rng, bg, L, N)
    end
    mu, glambda = gumbel_fit(scores)
    tailp = Float64(tailp)
    return gumbel_invcdf(1.0 - tailp, mu, glambda) + log(tailp) / lambda
end
