# Random number generators (Easel's `esl_random`). HMMER's calibration and stochastic
# traceback depend on these exact streams, so Julia's own generators cannot be used.

abstract type EaselRNG end

mutable struct MersenneRNG <: EaselRNG
    mt::Vector{UInt32}
    mti::Int
    seed::UInt32
end

mutable struct KnuthRNG <: EaselRNG
    x::UInt32
    seed::UInt32
end

function mix3(a::UInt32, b::UInt32, c::UInt32) # Bob Jenkins' mix()
    a -= b; a -= c; a ⊻= c >> 13
    b -= c; b -= a; b ⊻= a << 8
    c -= a; c -= b; c ⊻= b >> 13
    a -= b; a -= c; a ⊻= c >> 12
    b -= c; b -= a; b ⊻= a << 16
    c -= a; c -= b; c ⊻= b >> 5
    a -= b; a -= c; a ⊻= c >> 3
    b -= c; b -= a; b ⊻= a << 10
    c -= a; c -= b; c ⊻= b >> 15
    return c
end

arbitrary_seed() = max(rand(Random.RandomDevice(), UInt32), UInt32(1))

MersenneRNG(seed::Integer) = seed!(MersenneRNG(Vector{UInt32}(undef, 624), 0, 0), seed)
KnuthRNG(seed::Integer) = seed!(KnuthRNG(0, 0), seed)

function seed!(r::MersenneRNG, seed::Integer)
    r.seed = seed == 0 ? arbitrary_seed() : UInt32(seed)
    r.mt[1] = r.seed
    for z in 2:624
        r.mt[z] = 0x00010dcd * r.mt[z - 1]
    end
    refill!(r)
    return r
end

function seed!(r::KnuthRNG, seed::Integer)
    r.seed = seed == 0 ? arbitrary_seed() : UInt32(seed)
    r.x = mix3(r.seed, UInt32(87654321), UInt32(12345678))
    r.x == 0 && (r.x = 42)
    return r
end

function refill!(r::MersenneRNG)
    mt = r.mt
    @inbounds for z in 1:624
        y = (mt[z] & 0x80000000) | (mt[z == 624 ? 1 : z + 1] & 0x7fffffff)
        mt[z] = mt[z <= 227 ? z + 397 : z - 227] ⊻ (y >> 1) ⊻ (isodd(y) ? 0x9908b0df : 0x00000000)
    end
    r.mti = 0
    return r
end

function rand_uint32(r::MersenneRNG)
    r.mti >= 624 && refill!(r)
    x = @inbounds r.mt[r.mti += 1]
    x ⊻= x >> 11
    x ⊻= (x << 7) & 0x9d2c5680
    x ⊻= (x << 15) & 0xefc60000
    x ⊻= x >> 18
    return x
end

rand_uint32(r::KnuthRNG) = r.x = r.x * 0x00010dcd + 0x00000001

"Uniform random number in [0, 1)."
rand_uniform(r::EaselRNG) = Float64(rand_uint32(r)) / 4294967296.0
rand_uniform(r::Random.AbstractRNG) = rand(r)

"Uniform random integer in `0:n-1`."
function rand_roll(r::EaselRNG, n::Integer)
    factor = typemax(UInt32) ÷ UInt32(n)
    while true
        u = rand_uint32(r) ÷ factor
        u < n && return Int(u)
    end
    return
end
rand_roll(r::Random.AbstractRNG, n::Integer) = rand(r, 0:(n - 1))

# What can sample from a model: those of Julia too, if the numbers need not be those of HMMER
const AnyRNG = Union{EaselRNG, Random.AbstractRNG}

# 64-bit Mersenne Twister (Easel's `esl_rand64`), used only to subsample deep alignments.

mutable struct MersenneRNG64
    mt::Vector{UInt64}
    mti::Int
end

function MersenneRNG64(seed::Integer)
    mt = Vector{UInt64}(undef, 312)
    mt[1] = seed
    for z in 2:312
        mt[z] = 0x5851f42d4c957f2d * (mt[z - 1] ⊻ (mt[z - 1] >> 62)) + (z - 1) % UInt64
    end
    return MersenneRNG64(mt, 312)
end

function rand_uint64(r::MersenneRNG64)
    mt = r.mt
    if r.mti >= 312
        for z in 1:312
            y = (mt[z] & 0xffffffff80000000) | (mt[z == 312 ? 1 : z + 1] & 0x000000007fffffff)
            mt[z] = mt[z <= 156 ? z + 156 : z - 156] ⊻ (y >> 1) ⊻ (isodd(y) ? 0xb5026f5aa96619e9 : UInt64(0))
        end
        r.mti = 0
    end
    x = mt[r.mti += 1]
    x ⊻= (x >> 29) & 0x5555555555555555
    x ⊻= (x << 17) & 0x71d67fffeda60000
    x ⊻= (x << 37) & 0xfff7eee000000000
    x ⊻= x >> 43
    return x
end
rand_uniform(r::MersenneRNG64) = Float64(rand_uint64(r) >> 11) * (1.0 / 9007199254740992.0)
rand_open(r::MersenneRNG64) = (Float64(rand_uint64(r) >> 12) + 0.5) * (1.0 / 4503599627370496.0)

"Sample `m` of the integers `0:n-1` without replacement, in increasing order (Vitter's method D)."
function deal(rng::MersenneRNG64, m::Int, n::Int)
    out = sizehint!(Int[], m)
    j = -1
    qu1 = n - m + 1
    threshold = 13m
    mreal, nreal = Float64(m), Float64(n)
    minv = 1.0 / m
    Vprime = exp(minv * log(rand_uniform(rng)))
    qu1real = nreal - mreal + 1.0
    while m > 1 && n > threshold
        mmin1inv = 1.0 / (-1.0 + mreal)
        S = 0
        while true
            X = 0.0
            while true
                X = nreal * (-Vprime + 1.0)
                S = floor(Int, X)
                S < qu1 && break
                Vprime = exp(minv * log(rand_open(rng)))
            end
            U = rand_open(rng)
            y1 = exp(mmin1inv * log(U * nreal / qu1real))
            Vprime = y1 * (-X / nreal + 1.0) * (qu1real / (-S + qu1real))
            Vprime <= 1 && break
            y2 = 1.0
            top = nreal - 1.0
            bottom, limit = n - 1 > S ? (nreal - mreal, n - S) : (nreal - S - 1.0, qu1)
            for _ in (n - 1):-1:limit
                y2 = (y2 * top) / bottom
                top -= 1
                bottom -= 1
            end
            if nreal / (nreal - X) >= y1 * exp(mmin1inv * log(y2))
                Vprime = exp(mmin1inv * log(rand_open(rng)))
                break
            end
            Vprime = exp(minv * log(rand_open(rng)))
        end
        j += S + 1
        push!(out, j)
        n -= S + 1
        nreal = nreal - S - 1.0
        m -= 1
        mreal -= 1.0
        minv = mmin1inv
        qu1 -= S
        qu1real -= S
        threshold -= 13
    end
    if m > 1 # Vitter's method A
        top = Float64(n - m)
        nreal = Float64(n)
        while m >= 2
            U = rand_open(rng)
            S = 0
            quot = top / nreal
            while quot > U
                S += 1
                top -= 1
                nreal -= 1
                quot = (quot * top) / nreal
            end
            j += S + 1
            push!(out, j)
            nreal -= 1
            m -= 1
        end
        push!(out, j + floor(Int, round(nreal) * rand_uniform(rng)) + 1)
    else
        push!(out, j + floor(Int, n * Vprime) + 1)
    end
    return out
end
