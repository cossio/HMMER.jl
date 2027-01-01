# Domain definition: where in a target sequence the domains are, and how each one aligns.

"Scratch space for comparing sequences to models; each thread needs its own."
struct Workspace
    bytes::Vector{UInt8}
    words::Vector{Int16}
    fwd_parser::DPMatrix
    bck_parser::DPMatrix
    fwd::DPMatrix
    bck::DPMatrix
    # posterior probabilities for each residue: that a domain begins or ends here (both
    # cumulative), and that it is in a domain
    begins::Vector{Float32}
    ends::Vector{Float32}
    occupied::Vector{Float32}
    null2_scores::Vector{Float32}   # biased composition correction of each residue
    null2::Vector{Float32}
    trace::Trace
    rng::KnuthRNG
    reseed::Bool                    # restart `rng` for each region, for reproducible results
end
Workspace(seed::Integer=42) = Workspace(
    UInt8[], Int16[], DPMatrix(), DPMatrix(), DPMatrix(), DPMatrix(),
    Float32[], Float32[], Float32[], Float32[], Float32[], Trace(), KnuthRNG(seed), seed != 0,
)

"""
    Alignment

An alignment of (part of) a sequence to a model: annotated lines of equal length, with the
coordinates of their ends.
"""
struct Alignment
    hmm_name::String
    hmm_from::Int
    hmm_to::Int
    model_length::Int
    seq_name::String
    seq_from::Int
    seq_to::Int
    seq_length::Int
    model::String               # model consensus; `.` in insertions
    match::String               # identities and positive scores
    sequence::String            # aligned residues; `-` in deletions
    posterior::String           # confidence, from `0` to `9` and `*`
    rf::Union{String,Nothing}
    cs::Union{String,Nothing}
end
Base.length(a::Alignment) = ncodeunits(a.model)

"""
    Domain

One domain of a [`Hit`](@ref). `score` and `bias` are in bits. `c_evalue` (conditional) is the
E-value given that the sequence is a true hit, and `i_evalue` (independent) that of the domain
on its own. `alignment` is an [`Alignment`](@ref). `reported` and `included` tell whether the
domain satisfies the reporting and inclusion thresholds.
"""
mutable struct Domain
    env_from::Int               # envelope: the region of the sequence with the domain
    env_to::Int
    envelope_score::Float32     # nats, before corrections
    correction::Float32         # for biased composition, in nats
    accuracy::Float64           # expected fraction of correctly aligned residues
    alignment::Alignment
    score::Float32              # bits
    bias::Float64               # bits
    log_pvalue::Float64
    c_evalue::Float64
    i_evalue::Float64
    reported::Bool
    included::Bool
end

struct DomainSummary
    expected::Float32
    nregions::Int
    nclustered::Int
    noverlaps::Int
    nenvelopes::Int
    domains::Vector{Domain}
end

"""
    find_domains!(ws, p, lm, sq) -> DomainSummary or nothing

Find the domains in `sq`, given its Forward and Backward parser matrices in `ws`, by
heuristics on the posterior probabilities. Also leaves the biased composition corrections in
`ws.null2_scores`. `nothing` if the numbers left the range of single precision.
"""
function find_domains!(ws::Workspace, p::SearchProfile, lm::LengthModel, sq::Sequence)
    unihit = LengthModel(length(sq), false)
    return find_domains!(ws, p, lm, sq) do i, j, null2_done
        align_domain!(ws, p, unihit, sq, i, j, null2_done)
    end
end

"As above, with a function `f(i, j, null2_done)` that makes the `Domain` for each envelope."
function find_domains!(f, ws::Workspace, p::SearchProfile, lm::LengthModel, sq::Sequence)
    L = length(sq)
    decode_domains!(ws, lm) || return nothing
    resize!(ws.null2_scores, L)
    fill!(ws.null2_scores, 0f0)
    begins, ends, occupied = ws.begins, ws.ends, ws.occupied # entry i + 1 is residue i
    domains = Domain[]
    nregions = nclustered = noverlaps = nenvelopes = 0
    from = -1
    triggered = false
    for j in 1:L
        if !triggered
            if occupied[j + 1] - (begins[j + 1] - begins[j]) < 0.10f0 || from == -1
                from = j
            end
            triggered = occupied[j + 1] >= 0.25f0
        elseif occupied[j + 1] - (ends[j + 1] - ends[j]) < 0.10f0
            nregions += 1
            if has_several_domains(ws, from, j)
                nclustered += 1
                last = 0
                for (i2, j2) in cluster_domains!(ws, p, LengthModel(L, true), sq, from, j)
                    i2 <= last && (noverlaps += 1)
                    nenvelopes += 1
                    dom = f(i2, j2, true)
                    isnothing(dom) && continue
                    push!(domains, dom)
                    last = j2
                end
            else
                nenvelopes += 1
                dom = f(from, j, false)
                isnothing(dom) || push!(domains, dom)
            end
            from = -1
            triggered = false
        end
    end
    return DomainSummary(begins[L + 1], nregions, nclustered, noverlaps, nenvelopes, domains)
end

function decode_domains!(ws::Workspace, lm::LengthModel)
    fwd, bck = ws.fwd_parser, ws.bck_parser
    L = fwd.L
    begins, ends, occupied = ws.begins, ws.ends, ws.occupied
    foreach(v -> resize!(v, L + 1), (begins, ends, occupied))
    begins[1] = ends[1] = occupied[1] = 0f0
    f = 1f0 / special(bck, X_N, 0)
    for i in 1:L
        begins[i + 1] = begins[i] + special(fwd, X_B, i - 1) * special(bck, X_B, i - 1) * special(fwd, X_SCALE, i - 1) * f
        bck.own_scales && (f *= special(fwd, X_SCALE, i - 1) / special(bck, X_SCALE, i - 1))
        ends[i + 1] = ends[i] + special(fwd, X_E, i) * special(bck, X_E, i) * special(fwd, X_SCALE, i) * f
        outside = special(fwd, X_N, i - 1) * special(bck, X_N, i) * lm.loop * f
        outside += special(fwd, X_J, i - 1) * special(bck, X_J, i) * lm.loop * f
        outside += special(fwd, X_C, i - 1) * special(bck, X_C, i) * lm.loop * f
        occupied[i + 1] = 1f0 - outside
    end
    return !isinf(f)
end

"Whether some split of residues `from:to` is expected to have domains on both sides."
function has_several_domains(ws::Workspace, from::Int, to::Int)
    most = -1f0
    for z in from:to
        most = max(most, min(ws.ends[z + 1] - ws.ends[from], ws.begins[to + 1] - ws.begins[z]))
    end
    return most >= 0.20f0
end

"""
Align the envelope `i:j` of `sq` with maximum expected accuracy. Also calculates the biased
composition correction of its residues unless `null2_done`.
"""
function align_domain!(ws::Workspace, p::SearchProfile, lm::LengthModel, sq::Sequence, i::Int, j::Int, null2_done::Bool)
    dsq = sq.residues
    n = j - i + 1
    fwd, post = ws.fwd, ws.bck
    GC.@preserve dsq begin
        x = pointer(dsq, i)
        envelope_score = forward!(fwd, p, lm, x, n, Val(true))
        backward!(post, fwd, p, lm, x, n, Val(true))
    end
    decode!(post, fwd, post, lm) || return nothing
    accuracy = fwd # its memory is reused
    optimal_accuracy!(accuracy, post, p, lm)
    tr = optimal_accuracy_trace!(ws.trace, accuracy, post, p, lm)
    expected = special(accuracy, X_C, n)
    alignment = domain_alignment(p, sq, tr, i - 1)

    if !null2_done
        null2_by_expectation!(ws.null2, p, post)
        for pos in i:j
            ws.null2_scores[pos] = log32(ws.null2[dsq[pos] + 1])
        end
    end
    correction = 0f0
    for pos in i:j
        correction += ws.null2_scores[pos]
    end
    return Domain(
        i, j, envelope_score, correction, expected / (1.0 + (j - i)), alignment,
        0f0, 0.0, 0.0, 0.0, 0.0, false, false,
    )
end

"The display of the first domain in `tr`, whose residues are offset by `offset`."
function domain_alignment(p::SearchProfile, sq::Sequence, tr::Trace, offset::Int)
    hmm, abc = p.hmm, p.abc
    z1 = findfirst(==(State.M), tr.st)::Int
    z2 = findprev(==(State.M), tr.st, findnext(==(State.E), tr.st, z1)::Int)::Int
    n = z2 - z1 + 1
    model, match, seq, pp = ntuple(_ -> Base.StringVector(n), 4)
    consensus = hmm.consensus::Vector{UInt8}
    for (c, z) in enumerate(z1:z2)
        st, k = tr.st[z], Int(tr.k[z])
        if st == State.D
            model[c] = consensus[k]
            match[c] = UInt8(' ')
            seq[c] = UInt8('-')
            pp[c] = UInt8('.')
            continue
        end
        x = sq.residues[offset + tr.i[z]]
        pp[c] = encode_pp(tr.pp[z])
        if st == State.M
            model[c] = consensus[k]
            match[c] = x == abc.inmap[consensus[k] + 1] ? consensus[k] : match_odds(p, k, x) > 1 ? UInt8('+') : UInt8(' ')
            seq[c] = upperbyte(symbol(abc, x))
        else
            model[c] = UInt8('.')
            match[c] = UInt8(' ')
            seq[c] = lowerbyte(symbol(abc, x))
        end
    end
    annotation(::Nothing) = nothing
    annotation(line) = String([tr.st[z] == State.I ? UInt8('.') : line[tr.k[z]] for z in z1:z2])
    return Alignment(
        hmm.name, tr.k[z1], tr.k[z2], p.M, sq.name, offset + tr.i[z1], offset + tr.i[z2], length(sq),
        String(model), String(match), String(seq), String(pp), annotation(hmm.rf), annotation(hmm.cs),
    )
end

function match_odds(p::SearchProfile, k::Int, x::Integer)
    Q = nsegments(p.M, 4)
    z, q = segment_position(k, Q)
    return @inbounds p.fwd_odds[4 * (Q * Int(x) + q) + z + 1]
end

# --- Biased composition correction ----------------------------------------------------

"Null2 odds of each residue, from how often each state is used: row 0 of `ox`."
function null2_odds!(null2::Vector{Float32}, p::SearchProfile, ox::DPMatrix, outside::Float32)
    abc = p.abc
    Q = nsegments(p.M, 4)
    resize!(null2, abc.Kp)
    GC.@preserve p ox begin
        # four residues at once (there are 4 or 20), as each sum must wait for its previous step
        for x in 0:4:(abc.K - 1)
            a = pointer(ox.dp)
            r = pointer(p.fwd_odds) + x * Q * VS
            Base.Cartesian.@nexprs 4 n -> sv_n = VecF(0f0)
            for _ in 1:Q
                m, i = vload(VecF, a), vload(VecF, a + 2VS)
                Base.Cartesian.@nexprs 4 n -> sv_n = sv_n + m * vload(VecF, r + (n - 1) * Q * VS) + i
                a += 3VS
                r += VS
            end
            Base.Cartesian.@nexprs 4 n -> null2[x + n] = hsum(sv_n) + outside
        end
    end
    average_scores!(null2, abc)
    null2[abc.K + 1] = null2[abc.Kp - 1] = null2[abc.Kp] = 1f0
    return null2
end

"Null2 from the posterior probabilities `pp`; overwrites its row 0."
function null2_by_expectation!(null2::Vector{Float32}, p::SearchProfile, pp::DPMatrix)
    Q = nsegments(p.M, 4)
    L = pp.L
    norm = 1f0 / Float32(L)
    GC.@preserve pp begin
        base = pointer(pp.dp)
        for q in 0:(Q - 1), offset in (0, 2VS) # M and I
            a = base + q * 3VS + offset
            b = a + 3VS * Q
            sv = vload(VecF, b)
            for _ in 2:L
                b += 3VS * Q
                sv += vload(VecF, b)
            end
            vstore(sv * norm, a)
        end
    end
    outside = map((X_N, X_C, X_J)) do s
        v = special(pp, s, 1)
        for i in 2:L
            v += special(pp, s, i)
        end
        v * norm
    end
    return null2_odds!(null2, p, pp, outside[1] + outside[2] + outside[3])
end

"Null2 from one domain of a sampled trace, steps `z1:z2`; uses row 0 of `work`."
function null2_by_trace!(null2::Vector{Float32}, p::SearchProfile, tr::Trace, z1::Int, z2::Int, work::DPMatrix)
    Q = nsegments(p.M, 4)
    fill!(view(work.dp, 1:12Q), 0f0)
    n = 0
    for z in z1:z2 # within a domain, all residues are emitted by M and I
        tr.i[z] == 0 && continue
        n += 1
        r, q = segment_position(tr.k[z], Q)
        work.dp[12q + r + 1] += 1f0 # HMMER counts insertions as matches here
    end
    norm = 1f0 / Float32(n)
    for c in 1:12Q
        work.dp[c] *= norm
    end
    return null2_odds!(null2, p, work, 0f0)
end

# --- Regions with several domains -----------------------------------------------------

"Choose an index with probability proportional to `p`, as HMMER does."
@inline function choose(rng::EaselRNG, p::NTuple{N,Float32}) where {N}
    s = c = 0f0
    for x in p # compensated sum
        y = x - c
        t = s + y
        c = (t - s) - y
        s = t
    end
    p = s == 0 ? ntuple(_ -> Float32(1.0 / N), Val(N)) : p ./ s
    norm = 0.0
    for x in p
        norm += x
    end
    roll = rand_uniform(rng)
    s2 = 0.0
    for i in 1:N
        s2 += p[i]
        roll < s2 / norm && return i
    end
    return N
end

"Sample a path from the posterior distribution, given the Forward matrix `ox`."
function stochastic_trace!(tr::Trace, rng::EaselRNG, ox::DPMatrix, p::SearchProfile, lm::LengthModel)
    empty!(tr)
    i, k = ox.L, 0
    append_state!(tr, State.T, k, i)
    append_state!(tr, State.C, k, i)
    s0 = State.C
    while s0 != State.S
        if s0 == State.M
            m, ins, d = k == 1 ? (0f0, 0f0, 0f0) :
                (cell(ox, 0, i - 1, k - 1), cell(ox, 2, i - 1, k - 1), cell(ox, 1, i - 1, k - 1))
            path = (
                special(ox, X_B, i - 1) * transition(p, T_BM, k), m * transition(p, T_MM, k),
                ins * transition(p, T_IM, k), d * transition(p, T_DM, k),
            )
            s1 = (State.B, State.M, State.I, State.D)[choose(rng, path)]
            k -= 1
            i -= 1
        elseif s0 == State.D
            path = (cell(ox, 0, i, k - 1) * transition(p, T_MD, k - 1), cell(ox, 1, i, k - 1) * transition(p, T_DD, k - 1))
            s1 = (State.M, State.D)[choose(rng, path)]
            k -= 1
        elseif s0 == State.I
            path = (cell(ox, 0, i - 1, k) * transition(p, T_MI, k), cell(ox, 2, i - 1, k) * transition(p, T_II, k))
            s1 = (State.M, State.I)[choose(rng, path)]
            i -= 1
        elseif s0 == State.N
            s1 = i == 0 ? State.S : State.N
        elseif s0 == State.C || s0 == State.J
            s, e = s0 == State.C ? (X_C, lm.e_move) : (X_J, lm.e_loop)
            path = (special(ox, s, i - 1) * lm.loop, special(ox, X_E, i) * e * special(ox, X_SCALE, i))
            s1 = (s0, State.E)[choose(rng, path)]
        elseif s0 == State.E
            s1, k = choose_exit(rng, ox, i)
        else # B
            path = (special(ox, X_N, i) * lm.move, special(ox, X_J, i) * lm.move)
            s1 = (State.N, State.J)[choose(rng, path)]
        end
        append_state!(tr, s1, k, i)
        s1 == s0 && s1 in (State.N, State.J, State.C) && (i -= 1)
        s0 = s1
    end
    return reverse_trace!(tr)
end

function choose_exit(rng::EaselRNG, ox::DPMatrix, i::Int)
    Q = nsegments(ox.M, 4)
    roll = rand_uniform(rng)
    norm = 1f0 / special(ox, X_E, i)
    base = 12Q * i
    s = 0.0
    while true
        @inbounds for q in 0:(Q - 1), (offset, state) in ((0, State.M), (4, State.D))
            c = base + 12q + offset
            for z in 0:3
                s += ox.dp[c + z + 1] * norm
                roll < s && return state, z * Q + q + 1
            end
        end
        s > 0.99 || error("Forward matrix is inconsistent")
    end
end

"Where a domain starts and ends, on the sequence (i:j) and on the model (k:m), in one sample."
struct Segment
    sample::Int32
    i::Int32
    j::Int32
    k::Int32
    m::Int32
end

"""
Resolve the domains in region `from:to` of `sq` by sampling 200 paths and clustering the
domains in them. Returns their envelopes, in order.
"""
function cluster_domains!(ws::Workspace, p::SearchProfile, lm::LengthModel, sq::Sequence, from::Int, to::Int)
    nsamples = 200
    n = to - from + 1
    dsq, n2 = sq.residues, ws.null2_scores
    GC.@preserve dsq forward!(ws.fwd, p, lm, pointer(dsq, from), n, Val(true))
    reshape!(ws.bck, p.M, n, true)
    fill!(view(n2, from:to), 0f0)
    segments = Segment[]
    ws.reseed && seed!(ws.rng, ws.rng.seed)
    tr = ws.trace
    for t in 1:nsamples
        stochastic_trace!(tr, ws.rng, ws.fwd, p, lm)
        pos = from
        z = 1
        while true
            z1 = findnext(==(State.B), tr.st, z)
            isnothing(z1) && break
            z2 = findnext(==(State.E), tr.st, z1)::Int
            first, last = findnext(==(State.M), tr.st, z1)::Int, findprev(==(State.M), tr.st, z2)::Int
            seg = Segment(t, tr.i[first] + from - 1, tr.i[last] + from - 1, tr.k[first], tr.k[last])
            push!(segments, seg)
            null2_by_trace!(ws.null2, p, tr, z1, z2, ws.bck)
            for c in pos:(seg.i)
                n2[c] += 1f0
            end
            for c in max(pos, seg.i + 1):(seg.j)
                n2[c] += ws.null2[dsq[c] + 1]
            end
            pos = max(pos, seg.j + 1)
            z = z2
        end
        for c in pos:to
            n2[c] += 1f0
        end
    end
    for c in from:to
        n2[c] = log32(n2[c] / Float32(nsamples))
    end
    return significant_envelopes(segments, nsamples)
end

"Whether two sampled domains are the same one: they overlap by 80% on similar diagonals."
function same_domain(a::Segment, b::Segment)
    abs((a.i - a.k) - (b.i - b.k)) <= 4 || abs((a.j - a.m) - (b.j - b.m)) <= 4 || return false
    overlap = min(a.j, b.j) - max(a.i, b.i) + 1
    n = min(a.j - a.i + 1, b.j - b.i + 1)
    5overlap < 4n && return false
    overlap = min(a.m, b.m) - max(a.k, b.k) # without + 1, as in C HMMER
    n = min(a.m - a.k + 1, b.m - b.k + 1)
    return 5overlap >= 4n
end

"Cluster number of each item by single linkage; `linked` must be symmetric."
function single_linkage(linked, items::Vector)
    assignment = zeros(Int, length(items))
    todo = collect(length(items):-1:1)
    stack = Int[]
    nc = 0
    while !isempty(todo)
        push!(stack, pop!(todo))
        nc += 1
        while !isempty(stack)
            v = pop!(stack)
            assignment[v] = nc
            i = length(todo)
            while i > 0
                if linked(items[v], items[todo[i]])
                    push!(stack, todo[i])
                    todo[i] = todo[end]
                    pop!(todo)
                end
                i -= 1
            end
        end
    end
    return assignment, nc
end

function significant_envelopes(segments::Vector{Segment}, nsamples::Int)
    assignment, nc = single_linkage(same_domain, segments)
    found = @NamedTuple{i::Int, j::Int, prob::Float32}[]
    for c in 1:nc
        members = segments[assignment .== c]
        # members are in order of sample
        count = 1 + Base.count(x -> members[x].sample != members[x - 1].sample, 2:length(members))
        Float32(count) / Float32(nsamples) < 0.25f0 && continue
        threshold = ceil(Int, Float32(count) * 0.02f0)
        i = outermost([s.i for s in members], threshold, false)
        k = outermost([s.k for s in members], threshold, false)
        j = outermost([s.j for s in members], threshold, true)
        m = outermost([s.m for s in members], threshold, true)
        (i > j || k > m) && continue
        push!(found, (; i, j, prob=Float32(count) / Float32(nsamples)))
    end
    sort!(found; by=c -> c.i, alg=Base.Sort.MergeSort)
    # of envelopes that overlap by more than 80%, keep the more probable
    dropped = falses(length(found))
    for a in eachindex(found)
        for b in (a + 1):length(found)
            overlap = min(found[a].j, found[b].j) - max(found[a].i, found[b].i) + 1
            overlap == 0 && break # must not leave the outer loop
            n = min(found[a].j - found[a].i + 1, found[b].j - found[b].i + 1)
            if Float32(overlap) / Float32(n) >= 0.8
                dropped[found[a].prob > found[b].prob ? b : a] = true
            end
        end
    end
    return [(c.i, c.j) for (c, d) in zip(found, dropped) if !d]
end

"The outermost endpoint that at least `threshold` samples have; the most common one if none."
function outermost(points::Vector{Int32}, threshold::Int, from_right::Bool)
    lo, hi = extrema(points)
    counts = zeros(Int, hi - lo + 1)
    for x in points
        counts[x - lo + 1] += 1
    end
    c = from_right ? findlast(>=(threshold), counts) : findfirst(>=(threshold), counts)
    return Int(lo) - 1 + something(c, argmax(counts))
end
