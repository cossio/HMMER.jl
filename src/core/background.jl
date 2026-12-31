# The null model: i.i.d. residues with a geometric length distribution, plus the
# two-state HMM used by the biased-composition filter.

const AMINO_FREQUENCIES = Float32[
    0.0787945, 0.0151600, 0.0535222, 0.0668298, 0.0397062, 0.0695071, 0.0229198, 0.0590092,
    0.0594422, 0.0963728, 0.0237718, 0.0414386, 0.0482904, 0.0395639, 0.0540978, 0.0683364,
    0.0540687, 0.0673417, 0.0114135, 0.0304133,
]

mutable struct Background
    abc::Alphabet
    f::Vector{Float32}               # residue frequencies
    p1::Float32                      # probability of extending the sequence
    omega::Float32                   # prior probability of the null2 and null3 corrections
    odds::Matrix{Float32}            # bias filter emission odds: [state, digital code + 1]
    stay::Tuple{Float32,Float32}     # bias filter transitions out of the second state
end

function Background(abc::Alphabet)
    f = isnucleic(abc) ? fill(0.25f0, abc.K) : copy(AMINO_FREQUENCIES)
    return Background(abc, f, 350.0 / 351.0, 1.0 / 256.0, ones(Float32, 2, abc.Kp), (0f0, 0f0))
end
Base.copy(bg::Background) = Background(bg.abc, copy(bg.f), bg.p1, bg.omega, copy(bg.odds), bg.stay)

set_length!(bg::Background, L::Integer) = (bg.p1 = Float32(L) / Float32(L + 1); bg)

"Log likelihood of a sequence of length `L` under the length model, in nats."
null_score(bg::Background, L::Integer) = Float32(Float32(L) * log(Float64(bg.p1)) + log(1.0 - bg.p1))

"Set up the bias filter for a model of length `M` with average residue composition `compo`."
function set_filter!(bg::Background, M::Integer, compo::AbstractVector{Float32})
    abc = bg.abc
    L1 = Float32(M / 8.0)
    bg.stay = (1f0 / (L1 + 1f0), L1 / (L1 + 1f0))
    fill!(bg.odds, 1f0)
    for (state, e) in enumerate((bg.f, compo))
        for x in 1:(abc.K)
            bg.odds[state, x] = e[x] / bg.f[x]
        end
        for x in (abc.K + 2):(abc.Kp - 2)
            num = denom = 0f0
            for y in 1:(abc.K)
                if abc.degen[y, x]
                    num += e[y]
                    denom += bg.f[y]
                end
            end
            bg.odds[state, x] = denom > 0 ? num / denom : 0f0
        end
    end
    return bg
end

"Log likelihood under the two-state bias filter HMM; call `set_length!` first."
function filter_score(bg::Background, dsq::AbstractVector{UInt8})
    L = length(dsq)
    odds = bg.odds
    t00, t01 = bg.p1, 1f0 - bg.p1
    t10, t11 = bg.stay
    @inbounds begin
        x = Int(dsq[1]) + 1
        a = odds[1, x] * 0.999f0
        b = odds[2, x] * 0.001f0
        m = max(a, b)
        a /= m
        b /= m
        logsc = 0f0 + Float32(log(Float64(m)))
        for i in 2:L
            x = Int(dsq[i]) + 1
            a, b = (a * t00 + b * t10) * odds[1, x], (a * t01 + b * t11) * odds[2, x]
            m = max(a, b)
            a /= m
            b /= m
            logsc += Float32(log(Float64(m)))
        end
        logsc += Float32(log(Float64(a + b)))
    end
    return logsc + Float32(L) * log32(bg.p1) + log32(1f0 - bg.p1)
end
