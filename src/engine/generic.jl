# Dynamic programming in log space, without vectors. It is slow, but has more range and can align
# to the whole model. It is used by `align` for sequences where posterior decoding overflows, which
# happens when a sequence with several copies of a domain is aligned to the model as if it had only
# one, and to simulate the distributions of scores.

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
    logodds = p.logodds::LogOdds
    xsc = SpecialScores(length(dsq); multihit = false)
    loop, move = xsc.loop, xsc.move
    fwd = generic_forward(logodds, dsq, xsc)
    bck = generic_backward(logodds, dsq, loop, move)
    pp = generic_decode(fwd, bck, loop, move)
    return generic_optimal_accuracy(logodds, pp)
end

insertable(abc::Alphabet, x) = isresidue(abc, x) ? 0.0f0 : -Inf32

"Scores of the special states, for sequences of length `L`, and whether alignments to the model are local."
struct SpecialScores
    loop::Float32     # N->N, J->J, C->C
    move::Float32     # N->B, J->B, C->T
    e_loop::Float32   # E->J
    e_move::Float32   # E->C
    islocal::Bool
end

function SpecialScores(L::Integer; islocal::Bool = true, multihit::Bool = true)
    nj = multihit ? 1.0f0 : 0.0f0
    move = (2.0f0 + nj) / (Float32(L) + 2.0f0 + nj)
    e_loop, e_move = multihit ? (Float32(-LOG2), Float32(-LOG2)) : (-Inf32, 0.0f0)
    return SpecialScores(log(Float64(1.0f0 - move)), log(Float64(move)), e_loop, e_move, islocal)
end

"Scores of a model with those of consecutive nodes together, `[node, transition or residue + 1]`."
struct NodeScores
    M::Int
    abc::Alphabet
    tsc::Matrix{Float32}
    msc::Matrix{Float32}
end
NodeScores(lo::LogOdds) = NodeScores(lo.M, lo.abc, permutedims(lo.tsc), permutedims(lo.msc))

generic_forward(lo::LogOdds, dsq, xsc::SpecialScores) =
    fill_matrix!(fast_logsum, GenericMatrix(lo.M, length(dsq)), NodeScores(lo), dsq, xsc)

"Without the special cases of `max`, which make it slower."
fast_max(a::Float32, b::Float32) = ifelse(a > b, a, b)

"""
Fill the matrix of the Forward algorithm, if `plus` is a sum of probabilities, or of the Viterbi
algorithm, if it is `fast_max`.
"""
function fill_matrix!(plus::F, f::GenericMatrix, scores::NodeScores, dsq, xsc::SpecialScores) where {F}
    M, L = scores.M, length(dsq)
    column(s) = view(scores.tsc, :, s + 1)
    bm, mm, im, dm, md, dd, mi, ii = map(column, (T_BM, T_MM, T_IM, T_DM, T_MD, T_DD, T_MI, T_II))
    loop, move = xsc.loop, xsc.move
    exit = xsc.islocal ? 0.0f0 : -Inf32
    f.x[X_N, 1] = 0.0f0
    f.x[X_B, 1] = move
    f.x[X_E, 1] = f.x[X_J, 1] = f.x[X_C, 1] = -Inf32
    @inbounds for i in 1:L
        x = dsq[i]
        r, c = i, i + 1 # previous and current column
        isc = insertable(scores.abc, x)
        xB = f.x[X_B, r]
        msc = view(scores.msc, :, x + 1)
        m0, i0, d0 = view(f.M, :, r), view(f.I, :, r), view(f.D, :, r)
        m, ins, d = view(f.M, :, c), view(f.I, :, c), view(f.D, :, c)
        @simd ivdep for k in 1:M
            m[k + 1] = plus(plus(m0[k] + mm[k], i0[k] + im[k]), plus(xB + bm[k], d0[k] + dm[k])) + msc[k]
        end
        @simd ivdep for k in 2:M
            ins[k] = plus(m0[k] + mi[k], i0[k] + ii[k]) + isc
        end
        xE, mk, dk = -Inf32, m[1], d[1]
        for k in 1:M
            dk = d[k + 1] = plus(mk + md[k], dk + dd[k])
            mk = m[k + 1]
            xE = k < M ? plus(plus(mk + exit, dk + exit), xE) : plus(plus(mk, dk), xE)
        end
        f.x[X_E, c] = xE
        f.x[X_J, c] = plus(f.x[X_J, r] + loop, xE + xsc.e_loop)
        f.x[X_C, c] = plus(f.x[X_C, r] + loop, xE + xsc.e_move)
        f.x[X_N, c] = f.x[X_N, r] + loop
        f.x[X_B, c] = plus(f.x[X_N, c] + move, f.x[X_J, c] + move)
    end
    return f
end

"Score of a sequence, in nats, from the matrix of the Forward or Viterbi algorithm."
generic_score(f::GenericMatrix, xsc::SpecialScores) = f.x[X_C, end] + xsc.move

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
    foreach(a -> fill!(a, 0.0f0), (pp.M, pp.D, pp.I, pp.x))
    score = f.x[X_C, end] + move
    M = size(f.M, 1) - 1
    for c in axes(f.M, 2)[2:end]
        total = 0.0f0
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
    ox.x[X_N, 1] = ox.x[X_B, 1] = 0.0f0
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
        prob = 0.0f0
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

"The best score, in nats, of ungapped local alignments, of which a sequence has `nu` on average."
function generic_msv_score(lo::LogOdds, dsq, nu::Float32)
    M, L = lo.M, length(dsq)
    loop = log32(Float32(L) / Float32(L + 3))
    move = log32(3.0f0 / Float32(L + 3))
    tbm = log32(2.0f0 / (Float32(M) * Float32(M + 1)))
    tej = nu == 1 ? -Inf32 : log32((nu - 1.0f0) / nu)
    tec = log32(1.0f0 / nu)
    xN, xB, xJ, xC = 0.0f0, move, -Inf32, -Inf32
    row = fill(-Inf32, M)
    for x in dsq
        xE = diagonal = -Inf32
        @inbounds for k in 1:M
            sc = lo.msc[x + 1, k] + max(diagonal, xB + tbm)
            diagonal, row[k] = row[k], sc
            xE = max(xE, sc)
        end
        xJ = max(xJ + loop, xE + tej)
        xC = max(xC + loop, xE + tec)
        xN += loop
        xB = max(xN + move, xJ + move)
    end
    return xC + move
end

"""
Number of match, insert and delete states in the best alignment of a sequence, from the matrix of
the Viterbi algorithm.
"""
function viterbi_path_length(f::GenericMatrix, lo::LogOdds, dsq, xsc::SpecialScores)
    M, t = lo.M, lo.tsc
    same(a, b) = a == b || isfinite(a) && isfinite(b) && 2 * abs(Float64(a - b)) / abs(Float64(a + b)) <= 1.0f-5
    n = k = 0
    c = length(dsq) + 1
    st = State.C
    while st != State.N
        if st == State.C || st == State.J
            x, back = st == State.C ? (X_C, xsc.e_move) : (X_J, xsc.e_loop)
            if c > 1 && same(f.x[x, c], f.x[x, c - 1] + xsc.loop)
                c -= 1
            else
                same(f.x[x, c], f.x[X_E, c] + back) || error("the alignment can't be traced")
                st = State.E
            end
        elseif st == State.E
            xE = f.x[X_E, c]
            k = xsc.islocal ? something(findlast(sc -> same(xE, sc), view(f.M, 2:(M + 1), c))) : M
            st = same(xE, f.M[k + 1, c]) ? State.M : State.D
        elseif st == State.B
            st = same(f.x[X_B, c], f.x[X_N, c] + xsc.move) ? State.N : State.J
        else
            n += 1
            if st == State.M
                sc, msc = f.M[k + 1, c], lo.msc[dsq[c - 1] + 1, k]
                st = same(sc, f.x[X_B, c - 1] + t[T_BM + 1, k] + msc) ? State.B :
                    same(sc, f.M[k, c - 1] + t[T_MM + 1, k] + msc) ? State.M :
                    same(sc, f.I[k, c - 1] + t[T_IM + 1, k] + msc) ? State.I : State.D
                k -= 1
                c -= 1
            elseif st == State.D
                st = same(f.D[k + 1, c], f.M[k, c] + t[T_MD + 1, k]) ? State.M : State.D
                k -= 1
            else # I
                st = same(f.I[k + 1, c], f.M[k + 1, c - 1] + t[T_MI + 1, k + 1]) ? State.M : State.I
                c -= 1
            end
        end
    end
    return n
end
