# Dynamic programming in log space, without vectors. It is slow, but has more range: it is
# used by `align` for sequences where posterior decoding overflows, which happens when a
# sequence with several copies of a domain is aligned to the model as if it had only one.

"Matrices indexed `[node + 1, residue + 1]`, and special states `[state, residue + 1]`."
struct GenericMatrix
    M::Matrix{Float32}
    D::Matrix{Float32}
    I::Matrix{Float32}
    x::Matrix{Float32}
end
GenericMatrix(M::Int, L::Int) = GenericMatrix((fill(-Inf32, M + 1, L + 1) for _ in 1:3)..., fill(-Inf32, 5, L + 1))

"Aligned to the model as a single domain; see [`align`](@ref)."
function generic_trace(p::SearchProfile, dsq::Vector{UInt8})
    lm = LengthModel(length(dsq), false)
    logodds = p.logodds
    loop, move = log32(lm.loop), log32(lm.move)
    fwd = generic_forward(logodds, dsq, loop, move)
    bck = generic_backward(logodds, dsq, loop, move)
    pp = generic_decode(fwd, bck, loop, move)
    return generic_optimal_accuracy(logodds, pp)
end

insertable(abc::Alphabet, x) = isresidue(abc, x) ? 0f0 : -Inf32

function generic_forward(lo::LogOdds, dsq, loop, move)
    M, L, t = lo.M, length(dsq), lo.tsc
    f = GenericMatrix(M, L)
    f.x[X_N, 1] = 0f0
    f.x[X_B, 1] = move
    for i in 1:L
        x = dsq[i]
        r, c = i, i + 1 # previous and current column
        isc = insertable(lo.abc, x)
        xE = -Inf32
        for k in 1:M
            f.M[k + 1, c] = fast_logsum(
                fast_logsum(f.M[k, r] + t[T_MM + 1, k], f.I[k, r] + t[T_IM + 1, k]),
                fast_logsum(f.x[X_B, r] + t[T_BM + 1, k], f.D[k, r] + t[T_DM + 1, k]),
            ) + lo.msc[x + 1, k]
            if k < M
                f.I[k + 1, c] = fast_logsum(f.M[k + 1, r] + t[T_MI + 1, k + 1], f.I[k + 1, r] + t[T_II + 1, k + 1]) + isc
            end
            f.D[k + 1, c] = fast_logsum(f.M[k, c] + t[T_MD + 1, k], f.D[k, c] + t[T_DD + 1, k])
            xE = fast_logsum(fast_logsum(f.M[k + 1, c], f.D[k + 1, c]), xE)
        end
        f.x[X_E, c] = xE
        f.x[X_C, c] = fast_logsum(f.x[X_C, r] + loop, xE)
        f.x[X_N, c] = f.x[X_N, r] + loop
        f.x[X_B, c] = f.x[X_N, c] + move
    end
    return f
end

function generic_backward(lo::LogOdds, dsq, loop, move)
    M, L, t = lo.M, length(dsq), lo.tsc
    b = GenericMatrix(M, L)
    c = L + 1
    b.x[X_C, c] = move
    b.x[X_E, c] = move
    b.M[M + 1, c] = b.D[M + 1, c] = move
    for k in (M - 1):-1:1
        b.M[k + 1, c] = fast_logsum(move, b.D[k + 2, c] + t[T_MD + 1, k + 1])
        b.D[k + 1, c] = fast_logsum(move, b.D[k + 2, c] + t[T_DD + 1, k + 1])
    end
    for i in (L - 1):-1:0
        x = dsq[i + 1]
        c, n = i + 1, i + 2 # current and next column
        isc = insertable(lo.abc, x)
        xB = b.M[2, n] + t[T_BM + 1, 1] + lo.msc[x + 1, 1]
        for k in 2:M
            xB = fast_logsum(xB, b.M[k + 1, n] + t[T_BM + 1, k] + lo.msc[x + 1, k])
        end
        b.x[X_B, c] = xB
        b.x[X_N, c] = fast_logsum(b.x[X_N, n] + loop, xB + move)
        i == 0 && break
        xE = b.x[X_C, c] = b.x[X_E, c] = b.x[X_C, n] + loop
        b.M[M + 1, c] = b.D[M + 1, c] = xE
        for k in (M - 1):-1:1
            m = b.M[k + 2, n]
            msc = lo.msc[x + 1, k + 1]
            ins = b.I[k + 1, n]
            d = b.D[k + 2, c]
            b.M[k + 1, c] = fast_logsum(
                fast_logsum(m + t[T_MM + 1, k + 1] + msc, ins + t[T_MI + 1, k + 1] + isc),
                fast_logsum(xE, d + t[T_MD + 1, k + 1]),
            )
            b.I[k + 1, c] = fast_logsum(m + t[T_IM + 1, k + 1] + msc, ins + t[T_II + 1, k + 1] + isc)
            b.D[k + 1, c] = fast_logsum(m + t[T_DM + 1, k + 1] + msc, fast_logsum(d + t[T_DD + 1, k + 1], xE))
        end
    end
    return b
end

function generic_decode(f::GenericMatrix, b::GenericMatrix, loop, move)
    pp = GenericMatrix(size(f.M, 1) - 1, size(f.M, 2) - 1)
    foreach(a -> fill!(a, 0f0), (pp.M, pp.D, pp.I, pp.x))
    score = f.x[X_C, end] + move
    M = size(f.M, 1) - 1
    for c in axes(f.M, 2)[2:end]
        total = 0f0
        for k in 1:M
            total += pp.M[k + 1, c] = exp32(f.M[k + 1, c] + b.M[k + 1, c] - score)
            k < M && (total += pp.I[k + 1, c] = exp32(f.I[k + 1, c] + b.I[k + 1, c] - score))
        end
        for s in (X_N, X_C)
            pp.x[s, c] = exp32(f.x[s, c - 1] + b.x[s, c] + loop - score)
        end
        total += pp.x[X_N, c] + pp.x[X_C, c]
        scale = Float32(1.0 / total)
        pp.M[2:end, c] .*= scale
        pp.I[2:end, c] .*= scale
        pp.x[X_N, c] *= scale
        pp.x[X_C, c] *= scale
    end
    return pp
end

function generic_optimal_accuracy(lo::LogOdds, pp::GenericMatrix)
    M, L = size(pp.M) .- 1
    ox = GenericMatrix(M, L)
    # forbidden transitions multiply the path by a tiny number
    allow(t, k) = lo.tsc[t + 1, k + 1] == -Inf32 ? Float64(floatmin(Float32)) : 1.0
    tiny = Float64(floatmin(Float32))
    ox.x[X_N, 1] = ox.x[X_B, 1] = 0f0
    for i in 1:L
        r, c = i, i + 1
        xE = -Inf32
        for k in 1:M
            p = pp.M[k + 1, c]
            ox.M[k + 1, c] = max(
                allow(T_MM, k - 1) * (ox.M[k, r] + p), allow(T_IM, k - 1) * (ox.I[k, r] + p),
                allow(T_DM, k - 1) * (ox.D[k, r] + p), allow(T_BM, k - 1) * (ox.x[X_B, r] + p),
            )
            xE = max(xE, ox.M[k + 1, c])
            if k < M
                p = pp.I[k + 1, c]
                ox.I[k + 1, c] = max(allow(T_MI, k) * (ox.M[k + 1, r] + p), allow(T_II, k) * (ox.I[k + 1, r] + p))
            end
            ox.D[k + 1, c] = max(allow(T_MD, k - 1) * ox.M[k, c], allow(T_DD, k - 1) * ox.D[k, c])
        end
        xE = max(xE, ox.D[M + 1, c])
        ox.x[X_E, c] = xE
        ox.x[X_J, c] = max(ox.x[X_J, r] + pp.x[X_J, c], tiny * xE)
        ox.x[X_C, c] = max(ox.x[X_C, r] + pp.x[X_C, c], xE)
        ox.x[X_N, c] = ox.x[X_N, r] + pp.x[X_N, c]
        ox.x[X_B, c] = max(ox.x[X_N, c], ox.x[X_J, c])
    end

    tr = Trace()
    i, k = L, 0
    append_state!(tr, State.T, k, i)
    append_state!(tr, State.C, k, i)
    s0 = State.C
    while s0 != State.S
        c = i + 1
        if s0 == State.M
            path = (
                allow(T_MM, k - 1) * ox.M[k, c - 1], allow(T_IM, k - 1) * ox.I[k, c - 1],
                allow(T_DM, k - 1) * ox.D[k, c - 1], allow(T_BM, k - 1) * ox.x[X_B, c - 1],
            )
            s1 = (State.M, State.I, State.D, State.B)[argmax(path)]
            k -= 1
            i -= 1
        elseif s0 == State.D
            s1 = allow(T_MD, k - 1) * ox.M[k, c] >= allow(T_DD, k - 1) * ox.D[k, c] ? State.M : State.D
            k -= 1
        elseif s0 == State.I
            s1 = allow(T_MI, k) * ox.M[k + 1, c - 1] >= allow(T_II, k) * ox.I[k + 1, c - 1] ? State.M : State.I
            i -= 1
        elseif s0 == State.N
            s1 = i == 0 ? State.S : State.N
        elseif s0 == State.C
            s1 = ox.x[X_C, c - 1] + pp.x[X_C, c] > ox.x[X_E, c] ? State.C : State.E
        elseif s0 == State.J
            s1 = ox.x[X_J, c - 1] + pp.x[X_J, c] > tiny * ox.x[X_E, c] ? State.J : State.E
        elseif s0 == State.E
            best, s1 = -Inf32, State.M
            for j in 1:M
                ox.M[j + 1, c] >= best && ((best, s1, k) = (ox.M[j + 1, c], State.M, j))
                ox.D[j + 1, c] > best && ((best, s1, k) = (ox.D[j + 1, c], State.D, j))
            end
        else # B
            s1 = ox.x[X_N, c] > ox.x[X_J, c] ? State.N : State.J
        end
        prob = 0f0
        if s1 == State.M
            prob = pp.M[k + 1, i + 1]
        elseif s1 == State.I
            prob = pp.I[k + 1, i + 1]
        elseif s1 == s0 && s1 in (State.N, State.C, State.J)
            prob = pp.x[s1 == State.N ? X_N : s1 == State.C ? X_C : X_J, i + 1]
        end
        append_state!(tr, s1, k, i, prob)
        s1 == s0 && s1 in (State.N, State.J, State.C) && (i -= 1)
        s0 = s1
    end
    return reverse_trace!(tr)
end
