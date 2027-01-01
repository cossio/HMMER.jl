# The integer filters: SSV, MSV and Viterbi. Each returns a score in nats, `Inf32` when it
# overflows its range (which counts as passing).

residue(dsq::Ptr{UInt8}, i::Int) = Int(unsafe_load(dsq, i)) # 1-based position, 0-based code

"Shift lanes up by one: the value at node k moves to node k + 1. Lane 0 becomes `fill`."
@generated function shift_up(v::Vec{W,T}, fill::T) where {W,T}
    idx = Tuple([W; 0:(W - 2)])
    return :(shufflevector(v, Vec{$W,$T}(fill), Val{$idx}()))
end

"Broadcast the largest element to all lanes."
@generated function max_all(v::Vec{W,T}) where {W,T}
    body = Expr(:block)
    h = W ÷ 2
    while h >= 1
        idx = Tuple(xor(i, h) for i in 0:(W - 1))
        push!(body.args, :(v = max(v, shufflevector(v, Val{$idx}()))))
        h ÷= 2
    end
    push!(body.args, :v)
    return body
end

# --- SSV: the best single ungapped local alignment ------------------------------------
#
# Each lane follows one diagonal of the matrix, so that no data moves between lanes. For
# residue x, the table has the costs of all nodes in reverse order, twice over, so that
# consecutive nodes on consecutive diagonals can be read with one load. Padding costs reset
# a diagonal when it wraps around the end of the model. This layout is from hmmer-fast.

"A cost of the MSV filter, without the bias, as a signed number: 127 minus the saturated `bias + 127 - cost`."
signed_cost(cost::UInt8, bias::Int) = reinterpret(Int8, (max(0, bias + 127 - Int(cost)) % UInt8) ⊻ 0x7f)

function ssv_table(rb::Matrix{UInt8}, bias::Int)
    Kp, M = size(rb)
    W = BYTE_LANES
    bands = (M + W) ÷ W
    P = bands * W
    stride = 2P + W
    table = fill(Int8(127), stride * Kp)
    costs = fill(Int8(127), P)
    for x in 1:Kp
        for k in 1:M
            costs[k + 1] = signed_cost(rb[x, k], bias)
        end
        for u in 0:(stride - 1)
            table[(x - 1) * stride + u + 1] = costs[mod(P - 1 - u, P) + 1]
        end
    end
    return bands, table
end

@generated function ssv_band(table::Ptr{Int8}, P::Int, dsq::Ptr{UInt8}, L::Int, b0::Int, best::VecB, ::Val{B}) where {B}
    W = BYTE_LANES
    return quote
        $(Expr(:meta, :noinline))
        Base.Cartesian.@nexprs $B j -> (s_j = VecS(Int8(-128)))
        stride = 2P + $W
        lo = b0 * $W
        o = P - 2 + lo
        i = 0
        @inbounds while i < L
            n = min(L - i, o - lo + 1)
            for k in 0:(n - 1)
                row = table + Int(unsafe_load(dsq, i + k + 1)) * stride + o - k
                Base.Cartesian.@nexprs $B j -> begin
                    s_j = SIMD.sub_saturate(s_j, vload(VecS, row + (j - 1) * $W))
                    best = max(best, reinterpret(VecB, s_j))
                end
            end
            i += n
            o = lo + P - 1
        end
        best
    end
end

const SSV_BLOCK = 14 # bands scored at once, limited by the number of vector registers

@generated function ssv_remainder(table, P, dsq, L, b, best, n)
    ex = :best
    for k in 1:(SSV_BLOCK - 1)
        ex = :(n == $k ? ssv_band(table, P, dsq, L, b, best, Val($k)) : $ex)
    end
    return ex
end

"The best score of all diagonals, as an unsigned byte with an offset of 128."
function ssv_best(p::SearchProfile, dsq::Ptr{UInt8}, L::Int)
    best = VecB(0x80)
    P = p.ssv_bands * BYTE_LANES
    table = pointer(p.ssv_scores)
    b = 0
    GC.@preserve p begin
        while b + SSV_BLOCK <= p.ssv_bands
            best = ssv_band(table, P, dsq, L, b, best, Val(SSV_BLOCK))
            b += SSV_BLOCK
        end
        best = ssv_remainder(table, P, dsq, L, b, best, p.ssv_bands - b)
    end
    return Int(maximum(best))
end

"`nothing` when the MSV filter could find a better score with several segments."
function ssv_score(p, lm::LengthModel, dsq::Ptr{UInt8}, L::Int)
    tjbm = lm.tjb_b + p.tbm_b
    tjbm + p.tec_b + p.bias_b >= 127 && return nothing
    xE = ssv_best(p, dsq, L)
    if xE >= 255 - p.bias_b
        return BASE_B - tjbm < 128 ? nothing : Inf32
    end
    xE += BASE_B - tjbm - 128
    xE >= 255 - p.bias_b && return Inf32
    xJ = xE - p.tec_b
    xJ > BASE_B && return nothing
    return (Float32(xJ - lm.tjb_b) - Float32(BASE_B)) / SCALE_B - 3f0
end

# --- MSV: the best local alignment of several ungapped segments -----------------------

"The score for a model `p`, which is a [`SearchProfile`](@ref) or a [`PressedModel`](@ref)."
function msv_score(p, lm::LengthModel, dp::Vector{UInt8}, dsq::Ptr{UInt8}, L::Int)
    sc = ssv_score(p, lm, dsq, L)
    isnothing(sc) || return sc
    return GC.@preserve p multiple_segments_score(p, msv_table(p), lm, dp, dsq, L)
end
msv_table(p::SearchProfile) = Ptr{VecB}(pointer(p.msv_scores))

function multiple_segments_score(p, table::Ptr{V}, lm::LengthModel, dp::Vector{UInt8}, dsq::Ptr{UInt8}, L::Int) where {W,V<:Vec{W,UInt8}}
    Q = nsegments(p.M, W)
    length(dp) < Q * W && resize!(dp, Q * W)
    fill!(dp, 0x00)
    scores = Ptr{UInt8}(table)
    bias, base, tec = V(p.bias_b % UInt8), V(BASE_B % UInt8), V(p.tec_b % UInt8)
    tjbm = V((lm.tjb_b + p.tbm_b) % UInt8)
    xJ = V(0x00)
    xB = SIMD.sub_saturate(base, tjbm)
    GC.@preserve dp begin
        d = pointer(dp)
        for i in 1:L
            row = scores + residue(dsq, i) * Q * W
            xE = V(0x00)
            mp = shift_up(vload(V, d + (Q - 1) * W), 0x00)
            for q in 0:(Q - 1)
                sv = SIMD.add_saturate(max(mp, xB), bias)
                sv = SIMD.sub_saturate(sv, vload(V, row + q * W))
                xE = max(xE, sv)
                mp = vload(V, d + q * W)
                vstore(sv, d + q * W)
            end
            xE = max_all(xE)
            Int(xE[1]) + p.bias_b >= 255 && return Inf32
            xJ = max(xJ, SIMD.sub_saturate(xE, tec))
            xB = SIMD.sub_saturate(max(base, xJ), tjbm)
        end
    end
    return (Float32(Int(xJ[1]) - lm.tjb_b) - Float32(BASE_B)) / SCALE_B - 3f0
end

# --- Viterbi: the best gapped local alignment -----------------------------------------

"""
Every time that an alignment reaches `threshold`, if given, its end is added to `windows` and
the calculation starts afresh.
"""
function viterbi_score(p::SearchProfile, lm::LengthModel, dp::Vector{Int16}, dsq::Ptr{UInt8}, L::Int, threshold::Int=32768, windows=nothing)
    W = WORD_LANES
    S = 2W # bytes per vector
    Q = nsegments(p.M, W)
    length(dp) < 3Q * W && resize!(dp, 3Q * W)
    lowest = typemin(Int16)
    fill!(dp, lowest)
    neg = VecW(lowest)
    e_loop = lm.multihit ? -500 : -32768
    e_move = lm.multihit ? -500 : 0
    xN = BASE_W
    xB = xN + lm.move_w
    xJ = xC = -32768
    GC.@preserve p dp begin
        d = pointer(dp) # M, D, I of each segment in turn
        t0 = pointer(p.vit_transitions)
        tdd = t0 + 7Q * S
        for i in 1:L
            row = pointer(p.vit_scores) + residue(dsq, i) * Q * S
            t = t0
            dcv = xEv = dmax = neg
            xBv = VecW(xB % Int16)
            c = d + 3S * (Q - 1)
            mpv = shift_up(vload(VecW, c), lowest)
            dpv = shift_up(vload(VecW, c + S), lowest)
            ipv = shift_up(vload(VecW, c + 2S), lowest)
            c = d
            for _ in 1:Q
                sv = SIMD.add_saturate(xBv, vload(VecW, t))
                sv = max(sv, SIMD.add_saturate(mpv, vload(VecW, t + S)))
                sv = max(sv, SIMD.add_saturate(ipv, vload(VecW, t + 2S)))
                sv = max(sv, SIMD.add_saturate(dpv, vload(VecW, t + 3S)))
                sv = SIMD.add_saturate(sv, vload(VecW, row))
                row += S
                xEv = max(xEv, sv)
                mpv = vload(VecW, c)
                dpv = vload(VecW, c + S)
                ipv = vload(VecW, c + 2S)
                vstore(sv, c)
                vstore(dcv, c + S)
                dcv = SIMD.add_saturate(sv, vload(VecW, t + 4S))
                dmax = max(dmax, dcv)
                sv = SIMD.add_saturate(mpv, vload(VecW, t + 5S))
                vstore(max(sv, SIMD.add_saturate(ipv, vload(VecW, t + 6S))), c + 2S)
                t += 7S
                c += 3S
            end
            xE = Int(maximum(xEv))
            if xE >= threshold
                add_windows!(windows, d, p.M, xE, i, L)
                fill!(dp, lowest)
                continue
            end
            xE >= 32767 && return Inf32
            xC = max(xC, xE + e_move)
            xJ = max(xJ, xE + e_loop)
            xB = max(xJ + lm.move_w, xN + lm.move_w)
            dcv = shift_up(dcv, lowest)
            if Int(maximum(dmax)) + p.ddbound_w > xB # D->D paths may matter
                c, t = d + S, tdd
                for _ in 1:Q
                    dv = max(dcv, vload(VecW, c))
                    vstore(dv, c)
                    dcv = SIMD.add_saturate(dv, vload(VecW, t))
                    c += 3S
                    t += S
                end
                improving = true
                while improving
                    dcv = shift_up(dcv, lowest)
                    c, t = d + S, tdd
                    for _ in 1:Q
                        old = vload(VecW, c)
                        improving = any(dcv > old)
                        improving || break
                        dv = max(dcv, old)
                        vstore(dv, c)
                        dcv = SIMD.add_saturate(dv, vload(VecW, t))
                        c += 3S
                        t += S
                    end
                end
            else
                vstore(dcv, d + S)
            end
        end
    end
    xC > -32768 || return -Inf32
    return (Float32(xC) + Float32(lm.move_w) - Float32(BASE_W)) / SCALE_W - 3f0
end

"Add the nodes of row `i` with match score `xE` to `windows`, in the order in which HMMER does."
function add_windows!(windows::Vector, d::Ptr{Int16}, M::Int, xE::Int, i::Int, L::Int)
    Q = nsegments(M, WORD_LANES)
    nodes = [k for k in 1:M if unsafe_load(d, 3 * WORD_LANES * ((k - 1) % Q) + (k - 1) ÷ Q + 1) == xE]
    for k in sort!(nodes; by=k -> striped_order(k, M, 8))
        push!(windows, Window(i, 1, k, L))
    end
end
add_windows!(::Nothing, d, M, xE, i, L) = nothing
