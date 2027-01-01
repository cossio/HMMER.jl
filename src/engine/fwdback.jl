# Forward, Backward, posterior decoding and optimal accuracy alignment, in odds-ratio space
# with sparse rescaling.

# Indices of the special states in each row of `DPMatrix.x`
const X_E, X_N, X_J, X_B, X_C, X_SCALE = 1, 2, 3, 4, 5, 6

"""
A dynamic programming matrix. Row `i` (0 to L) of the main states has, for each segment, the
vectors M, D and I. A parser matrix has only one such row, but all rows of special states.
"""
mutable struct DPMatrix
    M::Int
    L::Int
    dp::Vector{Float32}
    x::Vector{Float32}
    log_scale::Float32
    own_scales::Bool
end
DPMatrix() = DPMatrix(0, 0, Float32[], Float32[], 0.0f0, false)

function reshape!(ox::DPMatrix, M::Int, L::Int, full::Bool)
    ox.M = M
    ox.L = L
    n = 12 * nsegments(M, 4) * (full ? L + 1 : 1)
    length(ox.dp) < n && resize!(ox.dp, n)
    length(ox.x) < 6 * (L + 1) && resize!(ox.x, 6 * (L + 1))
    return ox
end

@inline special(ox::DPMatrix, s::Int, i::Int) = @inbounds ox.x[6i + s]
@inline set_special!(ox::DPMatrix, s::Int, i::Int, v::Float32) = @inbounds ox.x[6i + s] = v
@inline function set_specials!(ox::DPMatrix, i::Int, E, N, J, B, C, scale)
    @inbounds begin
        x = ox.x
        x[6i + X_E] = E
        x[6i + X_N] = N
        x[6i + X_J] = J
        x[6i + X_B] = B
        x[6i + X_C] = C
        x[6i + X_SCALE] = scale
    end
    return nothing
end

@inline shift_up(v::VecF) = shift_up(v, 0.0f0)
"Shift lanes down by one: the value at node k moves to node k - 1. The last lane becomes 0."
@inline shift_down(v::VecF) = shufflevector(v, VecF(0.0f0), Val{(1, 2, 3, 4)}())
"Horizontal sum, in HMMER's order."
@inline function hsum(v::VecF)
    v += shufflevector(v, Val{(1, 2, 3, 0)}())
    v += shufflevector(v, Val{(2, 3, 0, 1)}())
    return v[1]
end

"Faster than `max`, which also takes care of NaNs."
@inline larger(a::VecF, b::VecF) = vifelse(a > b, a, b)

const VS = 16 # bytes in a VecF

"""
    forward!(ox, p, lm, dsq, L, Val(full)) -> score

Forward algorithm. Fills all of the matrix `ox` when `full`, and otherwise only the special
states. The score is in nats.
"""
function forward!(ox::DPMatrix, p::SearchProfile, lm::LengthModel, dsq::Ptr{UInt8}, L::Int, ::Val{full}) where {full}
    M = p.M
    reshape!(ox, M, L, full)
    Q = nsegments(M, 4)
    rowsize = 3VS * Q
    zero4 = VecF(0.0f0)
    fill!(view(ox.dp, 1:12Q), 0.0f0)
    xN, xJ, xC, xB = 1.0f0, 0.0f0, 0.0f0, lm.move
    set_specials!(ox, 0, 0.0f0, xN, xJ, xB, xC, 1.0f0)
    log_scale = 0.0f0
    GC.@preserve ox p begin
        t0 = pointer(p.fwd_transitions)
        tdd = t0 + 7VS * Q
        cur = Ptr{Float32}(pointer(ox.dp))
        for i in 1:L
            prev = cur
            full && (cur += rowsize)
            r = pointer(p.fwd_odds) + residue(dsq, i) * Q * VS
            t = t0
            dcv = xEv = zero4
            xBv = VecF(xB)
            a = prev + 3VS * (Q - 1)
            mpv = shift_up(vload(VecF, a))
            dpv = shift_up(vload(VecF, a + VS))
            ipv = shift_up(vload(VecF, a + 2VS))
            a, c = prev, cur
            for _ in 1:Q
                sv = xBv * vload(VecF, t)
                sv += mpv * vload(VecF, t + VS)
                sv += ipv * vload(VecF, t + 2VS)
                sv += dpv * vload(VecF, t + 3VS)
                sv *= vload(VecF, r)
                r += VS
                xEv += sv
                mpv = vload(VecF, a)
                dpv = vload(VecF, a + VS)
                ipv = vload(VecF, a + 2VS)
                vstore(sv, c)
                vstore(dcv, c + VS)
                dcv = sv * vload(VecF, t + 4VS)
                vstore(mpv * vload(VecF, t + 5VS) + ipv * vload(VecF, t + 6VS), c + 2VS)
                t += 7VS
                a += 3VS
                c += 3VS
            end
            # D->D paths
            dcv = shift_up(dcv)
            vstore(zero4, cur + VS)
            c, t = cur + VS, tdd
            for _ in 1:Q
                dv = dcv + vload(VecF, c)
                vstore(dv, c)
                dcv = dv * vload(VecF, t)
                t += VS
                c += 3VS
            end
            for _ in 1:3
                dcv = shift_up(dcv)
                c, t = cur + VS, tdd
                if M < 100
                    for _ in 1:Q
                        vstore(dcv + vload(VecF, c), c)
                        dcv *= vload(VecF, t)
                        t += VS
                        c += 3VS
                    end
                else # stop as soon as nothing changes
                    changed = Vec{4, Bool}(false)
                    for _ in 1:Q
                        old = vload(VecF, c)
                        dv = dcv + old
                        changed |= dv > old
                        vstore(dv, c)
                        dcv *= vload(VecF, t)
                        t += VS
                        c += 3VS
                    end
                    any(changed) || break
                end
            end
            c = cur + VS
            for _ in 1:Q
                xEv = vload(VecF, c) + xEv
                c += 3VS
            end
            xE = hsum(xEv)
            xN = xN * lm.loop
            xC = (xC * lm.loop) + (xE * lm.e_move)
            xJ = (xJ * lm.loop) + (xE * lm.e_loop)
            xB = (xJ * lm.move) + (xN * lm.move)
            scale = 1.0f0
            if xE > 1.0f4
                scale = xE
                xN /= xE
                xC /= xE
                xJ /= xE
                xB /= xE
                scale_row!(cur, Q, 1.0f0 / xE)
                log_scale = Float32(log_scale + log(Float64(xE)))
                xE = 1.0f0
            end
            set_specials!(ox, i, xE, xN, xJ, xB, xC, scale)
        end
    end
    ox.log_scale = log_scale
    ox.own_scales = true
    return Float32(log_scale + log(Float64(xC * lm.move)))
end

@inline function scale_row!(row::Ptr{Float32}, Q::Int, f::Float32)
    fv = VecF(f)
    for q in 0:(3Q - 1)
        vstore(vload(VecF, row + q * VS) * fv, row + q * VS)
    end
    return nothing
end

"""
    backward!(bck, fwd, p, lm, dsq, L, Val(full)) -> score

Backward algorithm; reuses the scale factors that Forward left in `fwd` where possible.
"""
function backward!(bck::DPMatrix, fwd::DPMatrix, p::SearchProfile, lm::LengthModel, dsq::Ptr{UInt8}, L::Int, ::Val{full}) where {full}
    M = p.M
    reshape!(bck, M, L, full)
    Q = nsegments(M, 4)
    rowsize = 3VS * Q
    zero4 = VecF(0.0f0)
    log_scale = 0.0f0
    own_scales = false
    GC.@preserve bck fwd p begin
        t0 = pointer(p.fwd_transitions)
        tlast = t0 + (7Q - 1) * VS     # last II
        ddlast = t0 + (8Q - 1) * VS
        base = Ptr{Float32}(pointer(bck.dp))
        lastseg = 3VS * (Q - 1)

        # Row L
        cur = base + (full ? L * rowsize : 0)
        xJ = xB = xN = 0.0f0
        xC = lm.move
        xE = xC * lm.e_move
        xEv = VecF(xE)
        for q in 0:(Q - 1)
            c = cur + q * 3VS
            vstore(xEv, c)
            vstore(xEv, c + VS)
            vstore(zero4, c + 2VS)
        end
        dcv = zero4
        dpv = shift_down(vload(VecF, cur + lastseg + VS))
        c, t = cur + lastseg + VS, ddlast
        for _ in 1:Q
            dcv = dpv * vload(VecF, t)
            dpv = vload(VecF, c) + dcv
            vstore(dpv, c)
            t -= VS
            c -= 3VS
        end
        propagate_deletes_back!(cur, ddlast, Q, dcv, xE)
        add_match_to_delete!(cur, t0, Q)
        scale = special(fwd, X_SCALE, L)
        if scale > 1
            xE /= scale
            xN /= scale
            xC /= scale
            xJ /= scale
            xB /= scale
            scale_row!(cur, Q, 1.0f0 / scale)
        end
        log_scale = log32(scale)
        set_specials!(bck, L, xE, xN, xJ, xB, xC, scale)

        for i in (L - 1):-1:1
            prev = cur
            full && (cur -= rowsize)
            r0 = pointer(p.fwd_odds) + residue(dsq, i + 1) * Q * VS
            r = r0 + (Q - 1) * VS
            t = tlast
            tmmv = shift_down(vload(VecF, t0 + VS))
            timv = shift_down(vload(VecF, t0 + 2VS))
            tdmv = shift_down(vload(VecF, t0 + 3VS))
            mpv = shift_down(vload(VecF, prev) * vload(VecF, r0))
            xBv = zero4
            a, c = prev + lastseg, cur + lastseg
            for _ in 1:Q
                ipv = vload(VecF, a + 2VS)
                mnext = vload(VecF, a) * vload(VecF, r)
                vstore(ipv * vload(VecF, t) + mpv * timv, c + 2VS)
                vstore(mpv * tdmv, c + VS)
                vstore(ipv * vload(VecF, t - VS) + mpv * tmmv, c)
                mpv = mnext
                r -= VS
                tdmv = vload(VecF, t - 3VS)
                timv = vload(VecF, t - 4VS)
                tmmv = vload(VecF, t - 5VS)
                xBv += mpv * vload(VecF, t - 6VS)
                t -= 7VS
                a -= 3VS
                c -= 3VS
            end
            xB = hsum(xBv)
            xC = xC * lm.loop
            xJ = (xB * lm.move) + (xJ * lm.loop)
            xN = (xB * lm.move) + (xN * lm.loop)
            xE = (xC * lm.e_move) + (xJ * lm.e_loop)
            xEv = VecF(xE)
            dpv = shift_down(vload(VecF, cur + VS) + xEv)
            dcv = zero4
            c, t = cur + lastseg, ddlast
            for _ in 1:Q
                dcv = dpv * vload(VecF, t)
                dpv = vload(VecF, c + VS) + (dcv + xEv)
                vstore(dpv, c + VS)
                vstore(vload(VecF, c) + xEv, c)
                t -= VS
                c -= 3VS
            end
            propagate_deletes_back!(cur, ddlast, Q, dcv, xE)
            add_match_to_delete!(cur, t0, Q)

            xB > 1.0e16 && (own_scales = true)
            scale = own_scales ? (xB > 1.0f4 ? xB : 1.0f0) : special(fwd, X_SCALE, i)
            if scale > 1
                xE /= scale
                xN /= scale
                xJ /= scale
                xB /= scale
                xC /= scale
                scale_row!(cur, Q, 1.0f0 / scale)
                log_scale = Float32(log_scale + log(Float64(scale)))
            end
            set_specials!(bck, i, xE, xN, xJ, xB, xC, scale)
        end

        # Row 0
        prev = base + (full ? rowsize : 0)
        r = pointer(p.fwd_odds) + residue(dsq, 1) * Q * VS
        xBv = zero4
        for q in 0:(Q - 1)
            mv = vload(VecF, prev + q * 3VS) * vload(VecF, r + q * VS)
            xBv += mv * vload(VecF, t0 + q * 7VS)
        end
        xB = hsum(xBv)
        xN = (xB * lm.move) + (xN * lm.loop)
        set_specials!(bck, 0, 0.0f0, xN, 0.0f0, xB, 0.0f0, 1.0f0)
    end
    bck.log_scale = log_scale
    bck.own_scales = own_scales
    return Float32(log_scale + log(Float64(xN)))
end

"""
Three more passes of D->D transitions, to cover paths that cross lanes. All values in D are at
least `xE`, and `dcv` can only decrease, because transitions are probabilities. Once it is less
than half a unit in the last place of `xE` the rest of the passes would change nothing.
"""
@inline function propagate_deletes_back!(cur::Ptr{Float32}, ddlast::Ptr{Float32}, Q::Int, dcv::VecF, xE::Float32)
    negligible = VecF(xE * 2.0f0^-26)
    for _ in 1:3
        dcv = shift_down(dcv)
        c, t = cur + 3VS * (Q - 1) + VS, ddlast
        for q in 1:Q
            q % 4 == 1 && all(dcv <= negligible) && return nothing
            dcv = dcv * vload(VecF, t)
            vstore(vload(VecF, c) + dcv, c)
            t -= VS
            c -= 3VS
        end
    end
    return nothing
end

@inline function add_match_to_delete!(cur::Ptr{Float32}, t0::Ptr{Float32}, Q::Int)
    dcv = shift_down(vload(VecF, cur + VS))
    for q in (Q - 1):-1:0
        c = cur + q * 3VS
        vstore(vload(VecF, c) + dcv * vload(VecF, t0 + (7q + T_MD) * VS), c)
        dcv = vload(VecF, c + VS)
    end
    return nothing
end

"""
    decode!(pp, fwd, bck, lm) -> Bool

Posterior probability of each state for each residue; `pp` may be `bck`. Returns `false` if
the calculation left the range of single precision.
"""
function decode!(pp::DPMatrix, fwd::DPMatrix, bck::DPMatrix, lm::LengthModel)
    L, M = fwd.L, fwd.M
    Q = nsegments(M, 4)
    f = 1.0f0 / special(bck, X_N, 0)
    own_scales = bck.own_scales
    pp === bck || reshape!(pp, M, L, true)
    fill!(view(pp.dp, 1:12Q), 0.0f0)
    fill!(view(pp.x, 1:5), 0.0f0)
    GC.@preserve pp fwd bck begin
        for i in 1:L
            offset = i * 3VS * Q
            c = Ptr{Float32}(pointer(pp.dp)) + offset
            a = Ptr{Float32}(pointer(fwd.dp)) + offset
            b = Ptr{Float32}(pointer(bck.dp)) + offset
            total = VecF(f * special(fwd, X_SCALE, i))
            for _ in 1:Q
                vstore(vload(VecF, a) * vload(VecF, b) * total, c)
                vstore(VecF(0.0f0), c + VS)
                vstore(vload(VecF, a + 2VS) * vload(VecF, b + 2VS) * total, c + 2VS)
                a += 3VS
                b += 3VS
                c += 3VS
            end
            bscale = special(bck, X_SCALE, i)
            for s in (X_N, X_J, X_C)
                set_special!(pp, s, i, special(fwd, s, i - 1) * special(bck, s, i) * lm.loop * f)
            end
            set_special!(pp, X_E, i, 0.0f0)
            set_special!(pp, X_B, i, 0.0f0)
            own_scales && (f *= special(fwd, X_SCALE, i) / bscale)
        end
    end
    return !isinf(f)
end

"""
    optimal_accuracy!(ox, pp, p, lm)

Fill `ox` for the alignment that maximizes the expected number of correctly aligned
residues, given the posterior probabilities `pp`.
"""
function optimal_accuracy!(ox::DPMatrix, pp::DPMatrix, p::SearchProfile, lm::LengthModel)
    M, L = pp.M, pp.L
    reshape!(ox, M, L, true)
    Q = nsegments(M, 4)
    inf4, zero4 = VecF(-Inf32), VecF(0.0f0)
    fill!(view(ox.dp, 1:12Q), -Inf32)
    set_specials!(ox, 0, -Inf32, 0.0f0, -Inf32, 0.0f0, -Inf32, 1.0f0)
    allow(tv, v) = vifelse(tv > zero4, v, zero4)
    GC.@preserve ox pp p begin
        t0 = pointer(p.fwd_transitions)
        tdd = t0 + 7VS * Q
        cur = Ptr{Float32}(pointer(ox.dp))
        for i in 1:L
            prev = cur
            cur += 3VS * Q
            r = Ptr{Float32}(pointer(pp.dp)) + i * 3VS * Q
            t = t0
            dcv = xEv = inf4
            xBv = VecF(special(ox, X_B, i - 1))
            a = prev + 3VS * (Q - 1)
            mpv = shift_up(vload(VecF, a), -Inf32)
            dpv = shift_up(vload(VecF, a + VS), -Inf32)
            ipv = shift_up(vload(VecF, a + 2VS), -Inf32)
            a, c = prev, cur
            for _ in 1:Q
                sv = allow(vload(VecF, t), xBv)
                sv = larger(sv, allow(vload(VecF, t + VS), mpv))
                sv = larger(sv, allow(vload(VecF, t + 2VS), ipv))
                sv = larger(sv, allow(vload(VecF, t + 3VS), dpv))
                sv += vload(VecF, r)
                xEv = larger(xEv, sv)
                mpv = vload(VecF, a)
                dpv = vload(VecF, a + VS)
                ipv = vload(VecF, a + 2VS)
                vstore(sv, c)
                vstore(dcv, c + VS)
                dcv = allow(vload(VecF, t + 4VS), sv)
                sv = allow(vload(VecF, t + 5VS), mpv)
                sv = larger(sv, allow(vload(VecF, t + 6VS), ipv))
                vstore(sv + vload(VecF, r + 2VS), c + 2VS)
                t += 7VS
                r += 3VS
                a += 3VS
                c += 3VS
            end
            dcv = shift_up(dcv, -Inf32)
            c, t = cur + VS, tdd
            for _ in 1:Q
                dv = larger(dcv, vload(VecF, c))
                vstore(dv, c)
                dcv = allow(vload(VecF, t), dv)
                t += VS
                c += 3VS
            end
            for _ in 1:3 # propagate across lanes, until it makes no difference
                dcv = shift_up(dcv, -Inf32)
                c, t = cur + VS, tdd
                improving = true
                for _ in 1:Q
                    dv = vload(VecF, c)
                    improving = any(dcv > dv)
                    improving || break
                    vstore(larger(dcv, dv), c)
                    dcv = allow(vload(VecF, t), dcv)
                    t += VS
                    c += 3VS
                end
                improving || break
            end
            c = cur + VS
            for _ in 1:Q
                xEv = larger(xEv, vload(VecF, c))
                c += 3VS
            end
            xE = maximum(xEv)
            from(allowed, v) = allowed == 0 ? 0.0f0 : v
            xJ = max(from(lm.loop, special(ox, X_J, i - 1) + special(pp, X_J, i)), from(lm.e_loop, xE))
            xC = max(from(lm.loop, special(ox, X_C, i - 1) + special(pp, X_C, i)), from(lm.e_move, xE))
            xN = from(lm.loop, special(ox, X_N, i - 1) + special(pp, X_N, i))
            xB = max(from(lm.move, xN), from(lm.move, xJ))
            set_specials!(ox, i, xE, xN, xJ, xB, xC, 1.0f0)
        end
    end
    return ox
end

# Lane and vector of node `k`, from 0, when nodes are striped in `Q` vectors. Division of 32 bits is faster.
@inline segment_position(k::Integer, Q::Int) = Int.(divrem((k - 1) % UInt32, Q % UInt32))

# Element access by node, for tracebacks. `state` is 0, 1, 2 for M, D, I.
@inline function cell(ox::DPMatrix, state::Int, i::Integer, k::Integer)
    Q = nsegments(ox.M, 4)
    z, q = segment_position(k, Q)
    return @inbounds ox.dp[12Q * i + 12q + 4state + z + 1]
end
"Transition `t` as stored for node `k`; see `stripe_transitions!`."
@inline function transition(p::SearchProfile, t::Int, k::Integer)
    Q = nsegments(p.M, 4)
    z, q = segment_position(k, Q)
    return @inbounds p.fwd_transitions[4 * (t == T_DD ? 7Q + q : 7q + t) + z + 1]
end

"Trace back an optimal accuracy alignment into `tr`."
function optimal_accuracy_trace!(tr::Trace, ox::DPMatrix, pp::DPMatrix, p::SearchProfile, lm::LengthModel)
    empty!(tr)
    i, k = ox.L, 0
    from(allowed, v) = allowed == 0 ? -Inf32 : v
    append_state!(tr, State.T, k, i)
    append_state!(tr, State.C, k, i)
    s0 = State.C
    while s0 != State.S
        if s0 == State.M
            path = (
                k == 1 ? from(transition(p, T_MM, k), 0.0f0) : from(transition(p, T_MM, k), cell(ox, 0, i - 1, k - 1)),
                k == 1 ? from(transition(p, T_IM, k), 0.0f0) : from(transition(p, T_IM, k), cell(ox, 2, i - 1, k - 1)),
                k == 1 ? from(transition(p, T_DM, k), 0.0f0) : from(transition(p, T_DM, k), cell(ox, 1, i - 1, k - 1)),
                from(transition(p, T_BM, k), special(ox, X_B, i - 1)),
            )
            s1 = (State.M, State.I, State.D, State.B)[argmax(path)]
            k -= 1
            i -= 1
        elseif s0 == State.D
            m = from(transition(p, T_MD, k - 1), cell(ox, 0, i, k - 1))
            d = from(transition(p, T_DD, k - 1), cell(ox, 1, i, k - 1))
            s1 = m >= d ? State.M : State.D
            k -= 1
        elseif s0 == State.I
            m = from(transition(p, T_MI, k), cell(ox, 0, i - 1, k))
            ii = from(transition(p, T_II, k), cell(ox, 2, i - 1, k))
            s1 = m >= ii ? State.M : State.I
            i -= 1
        elseif s0 == State.N
            s1 = i == 0 ? State.S : State.N
        elseif s0 == State.C
            c = from(lm.loop, special(ox, X_C, i - 1) + special(pp, X_C, i))
            e = from(lm.e_move, special(ox, X_E, i))
            s1 = c > e ? State.C : State.E
        elseif s0 == State.J
            j = from(lm.loop, special(ox, X_J, i - 1) + special(pp, X_J, i))
            e = from(lm.e_loop, special(ox, X_E, i))
            s1 = j > e ? State.J : State.E
        elseif s0 == State.E
            s1, k = best_exit(ox, i)
        else # B
            n = from(lm.move, special(ox, X_N, i))
            j = from(lm.move, special(ox, X_J, i))
            s1 = n > j ? State.N : State.J
        end
        prob = 0.0f0
        if s1 == State.M
            prob = cell(pp, 0, i, k)
        elseif s1 == State.I
            prob = cell(pp, 2, i, k)
        elseif s1 == s0 && s1 in (State.N, State.C, State.J)
            prob = special(pp, s1 == State.N ? X_N : s1 == State.C ? X_C : X_J, i)
        end
        append_state!(tr, s1, k, i, prob)
        s1 == s0 && s1 in (State.N, State.J, State.C) && (i -= 1)
        s0 = s1
    end
    return reverse_trace!(tr)
end

"The best state to end in, resolving ties as HMMER's striped traversal does."
function best_exit(ox::DPMatrix, i::Int)
    Q = nsegments(ox.M, 4)
    best = -Inf32
    state, kbest = State.M, 0
    base = 12Q * i
    @inbounds for q in 0:(Q - 1)
        for z in 0:3
            v = ox.dp[base + 12q + z + 1]
            v >= best && ((best, state, kbest) = (v, State.M, z * Q + q + 1))
        end
        for z in 0:3
            v = ox.dp[base + 12q + 4 + z + 1]
            v > best && ((best, state, kbest) = (v, State.D, z * Q + q + 1))
        end
    end
    return state, kbest
end
