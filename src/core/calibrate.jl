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
function calibrate!(hmm::ProfileHMM, bg::Background; seed::Integer=42, EmL::Integer=200, EmN::Integer=200,
                    EvL::Integer=200, EvN::Integer=200, EfL::Integer=100, EfN::Integer=200, Eft::Real=0.04)
    bg = copy(bg)
    rng = KnuthRNG(seed)
    lambda = LOG2 + 1.44 / (hmm.M * mean_match_relative_entropy(hmm, bg))
    with_flush_to_zero() do
        p = SearchProfile(hmm, bg)
        dpb, dpw, ox = UInt8[], Int16[], DPMatrix()
        finite(sc, maxsc) = isinf(sc) && sc > 0 ? maxsc : sc
        maxb = Float32((255 - BASE_B) / SCALE_B)
        maxw = Float32((32767.0 - BASE_W) / SCALE_W)
        msv = random_scores((lm, dsq, L) -> finite(msv_score(p, lm, dpb, dsq, L), maxb), rng, bg, EmL, EmN)
        vit = random_scores((lm, dsq, L) -> finite(viterbi_score(p, lm, dpw, dsq, L), maxw), rng, bg, EvL, EvN)
        fwd = random_scores((lm, dsq, L) -> forward!(ox, p, lm, dsq, L, Val(false)), rng, bg, EfL, EfN)
        mu, glambda = gumbel_fit(fwd)
        tailp = Float64(Eft)
        tau = gumbel_invcdf(1.0 - tailp, mu, glambda) + log(tailp) / lambda
        hmm.evparam = (gumbel_fit_mu(msv, lambda), lambda, gumbel_fit_mu(vit, lambda), lambda, tau, lambda)
    end
    return hmm
end
