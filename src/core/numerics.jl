# Small numerical helpers (Easel's `esl_vectorops`, `esl_stats`, `esl_gumbel`,
# `esl_exponential`). The order of operations and the mix of single and double precision
# follow the C code, because printed results depend on them.

const LOG2 = 0.69314718055994529
const LOG2R = 1.44269504088896341

"Kahan compensated sum."
function kahan_sum(v::AbstractVector{T}) where {T <: AbstractFloat}
    s = c = zero(T)
    @inbounds for x in v
        y = x - c
        t = s + y
        c = (t - s) - y
        s = t
    end
    return s
end

function normalize!(v::AbstractVector{T}) where {T <: AbstractFloat}
    s = kahan_sum(v)
    if s != 0
        v ./= s
    else
        fill!(v, T(1.0 / length(v)))
    end
    return v
end

# Logarithm and exponential in single precision, as computed by the C libraries of Linux
# (glibc and musl) for HMMER, to the last bit. From ARM's optimized routines (MIT license).
const LOG_TABLE = ( # 1/c and log(c), for c near the center of 16 intervals
    (0x1.661ec79f8f3bep+0, -0x1.57bf7808caadep-2),
    (0x1.571ed4aaf883dp+0, -0x1.2bef0a7c06ddbp-2),
    (0x1.49539f0f010b0p+0, -0x1.01eae7f513a67p-2),
    (0x1.3c995b0b80385p+0, -0x1.b31d8a68224e9p-3),
    (0x1.30d190c8864a5p+0, -0x1.6574f0ac07758p-3),
    (0x1.25e227b0b8ea0p+0, -0x1.1aa2bc79c8100p-3),
    (0x1.1bb4a4a1a343fp+0, -0x1.a4e76ce8c0e5ep-4),
    (0x1.12358f08ae5bap+0, -0x1.1973c5a611cccp-4),
    (0x1.0953f419900a7p+0, -0x1.252f438e10c1ep-5),
    (0x1.0000000000000p+0, 0x0p+0),
    (0x1.e608cfd9a47acp-1, 0x1.aa5aa5df25984p-5),
    (0x1.ca4b31f026aa0p-1, 0x1.c5e53aa362eb4p-4),
    (0x1.b2036576afce6p-1, 0x1.526e57720db08p-3),
    (0x1.9c2d163a1aa2dp-1, 0x1.bc2860d224770p-3),
    (0x1.886e6037841edp-1, 0x1.1058bc8a07ee1p-2),
    (0x1.767dcf5534862p-1, 0x1.4043057b6ee09p-2),
)
function log32(x::Float32)
    x == 1 && return 0.0f0
    if !(floatmin(Float32) <= x < Inf32)
        (x < 0 || isnan(x)) && return NaN32
        return x == 0 ? -Inf32 : isinf(x) ? x : Float32(log(Float64(x)))
    end
    # x = 2^k z, with z in [0.7, 1.4)
    ix = reinterpret(UInt32, x)
    tmp = ix - 0x3f330000
    k = reinterpret(Int32, tmp) >> 23
    inv_c, log_c = @inbounds LOG_TABLE[(tmp >> 19) % 16 + 1]
    z = Float64(reinterpret(Float32, ix - (tmp & 0xff800000)))
    r = z * inv_c - 1.0
    y0 = log_c + k * 0x1.62e42fefa39efp-1
    r2 = r * r
    y = 0x1.5575b0be00b6ap-2 * r - 0x1.ffffef20a4123p-2
    y = -0x1.00ea348b88334p-2 * r2 + y
    return Float32(y * r2 + (y0 + r))
end

# Bits of 2^(i/32), minus i << 47
const EXP_TABLE = ntuple(i -> reinterpret(UInt64, 2.0^((i - 1) / 32)) - (UInt64(i - 1) << 47), 32)
function exp32(x::Float32)
    abs(x) >= 87.0f0 && return Float32(exp(Float64(x)))
    # x = log(2) (k + r) / 32
    z = 0x1.71547652b82fep+5 * Float64(x)
    kd = z + 0x1.8p52
    ki = reinterpret(UInt64, kd)
    kd -= 0x1.8p52
    r = z - kd
    s = reinterpret(Float64, @inbounds(EXP_TABLE[ki % 32 + 1]) + (ki << 47))
    a = 0x1.c6af84b912394p-20 * r + 0x1.ebfce50fac4f3p-13
    y = 0x1.62e42ff0c52d6p-6 * r + 1.0
    return Float32((a * (r * r) + y) * s)
end

function log_sum(v::AbstractVector{Float64})
    m = maximum(v)
    m == Inf && return Inf
    s = 0.0
    for x in v
        x > m - 500.0 && (s += exp(x - m))
    end
    return log(s) + m
end

function relative_entropy(p::AbstractVector{Float32}, q::AbstractVector{Float32})
    kl = 0.0f0
    @inbounds for i in eachindex(p, q)
        p[i] > 0 || continue
        q[i] == 0 && return Inf32
        kl = Float32(kl + p[i] * log2(Float64(p[i] / q[i])))
    end
    return kl
end

const LOGGAMMA_COEF = (
    4.694580336184385e+4, -1.560605207784446e+5, 2.065049568014106e+5,
    -1.388934775095388e+5, 5.031796415085709e+4, -9.601592329182778e+3,
    8.78585593089525e+2, -3.155153906098611e+1, 2.908143421162229e-1,
    -2.319827630494973e-4, 1.251639670050933e-10,
)

function log_gamma(x::Float64)
    xx = x - 1.0
    tx = tmp = xx + 11.0
    value = 1.0
    for i in 11:-1:1
        value += LOGGAMMA_COEF[i] / tmp
        tmp -= 1.0
    end
    value = log(value)
    tx += 0.5
    return value + (0.918938533 + (xx + 0.5) * log(tx) - tx)
end

"Root of increasing or decreasing `f` between `xl` and `xr`, to absolute tolerance `tol`."
function bisect(f, xl::Float64, xr::Float64, tol::Float64)
    fl = f(xl)
    fr = f(xr)
    fl * fr >= 0 && error("bisection: the bracket [$xl, $xr] does not enclose a root")
    for _ in 1:100
        x = (xl + xr) / 2
        fx = f(x)
        xmag = xl < 0 && xr > 0 ? 0.0 : x
        (fx == 0 || xr - xl < tol + 1.0e-12 * xmag) && return x
        if (fl > 0) == (fx > 0)
            xl = x
            fl = fx
        else
            xr = x
        end
    end
    error("bisection failed to converge")
end

# Gumbel distribution
gumbel_invcdf(p, mu, lambda) = mu - log(-1.0 * log(p)) / lambda

function gumbel_surv(x, mu, lambda)
    y = lambda * (x - mu)
    ey = -exp(-y)
    return abs(ey) < 5.0e-9 ? -ey : 1 - exp(ey)
end

function gumbel_invsurv(p, mu, lambda)
    log_part = p < 5.0e-9 ? (p^p - 1) / p : log(-1.0 * log(1 - p))
    return mu - log_part / lambda
end

function gumbel_logsurv(x, mu, lambda)
    y = lambda * (x - mu)
    ey = -exp(-y)
    abs(ey) < 5.0e-9 && return -y
    abs(exp(ey)) < 5.0e-9 && return -exp(ey)
    return log(1 - exp(ey))
end

"Maximum likelihood location of a Gumbel with known `lambda`."
gumbel_fit_mu(x::Vector{Float64}, lambda) = -log(foldl((s, xi) -> s + exp(-lambda * xi), x; init = 0.0) / length(x)) / lambda

function lawless416(x::Vector{Float64}, lambda)
    esum = xesum = xxesum = xsum = 0.0
    for xi in x
        e = exp(-1.0 * lambda * xi)
        xsum += xi
        xesum += xi * e
        xxesum += xi * xi * e
        esum += e
    end
    f = (1.0 / lambda) - (xsum / length(x)) + (xesum / esum)
    df = ((xesum / esum) * (xesum / esum)) - (xxesum / esum) - (1.0 / (lambda * lambda))
    return f, df
end

"Maximum likelihood `(mu, lambda)` of a Gumbel."
function gumbel_fit(x::Vector{Float64})
    n = length(x)
    xsum = sqsum = 0.0
    for xi in x
        xsum += xi
        sqsum += xi * xi
    end
    variance = abs((sqsum - xsum * xsum / n) / (n - 1.0))
    lambda = pi / sqrt(6.0 * variance)
    converged = false
    for _ in 1:100
        fx, dfx = lawless416(x, lambda)
        converged = abs(fx) < 1.0e-5
        converged && break
        lambda -= fx / dfx
        lambda <= 0 && (lambda = 0.001)
    end
    if !converged # fall back on bisection
        left = 0.0
        right = pi / sqrt(6.0 * variance)
        while first(lawless416(x, right)) > 0
            right *= 2
            right > 1000 && error("Gumbel fit failed: could not bracket the root")
        end
        for _ in 1:100
            lambda = (left + right) / 2
            fx = first(lawless416(x, lambda))
            abs(fx) < 1.0e-5 && break
            fx > 0 ? (left = lambda) : (right = lambda)
        end
    end
    return gumbel_fit_mu(x, lambda), lambda
end

# Exponential distribution
exp_surv(x, mu, lambda) = x < mu ? 1.0 : exp(-lambda * (x - mu))
exp_logsurv(x, mu, lambda) = x < mu ? 0.0 : -lambda * (x - mu)
