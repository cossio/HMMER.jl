# Comparing a nucleic model to sequences as long as chromosomes, as nhmmer does.
#
# Instead of whole sequences, the filters select short windows around candidate matches.
# Every alignment found in a window is a hit on its own.

# The bias filter is scaled down in windows longer than these
const BIAS_LENGTH_SSV, BIAS_LENGTH_VITERBI, BIAS_LENGTH_FORWARD = 110, 240, 1000
const MAX_WINDOW = 80_000           # longer windows are split before Forward
const MIN_ALIGNMENT = 8             # shorter alignments are not reliable
const ENVELOPE_MARGIN = 20          # of envelopes around alignments

"A diagonal of the alignment matrix that ends at node `k`, later widened to a window of the target."
struct Window
    from::Int                       # first residue
    length::Int
    k::Int
    # only for windows found with an FM-index:
    fm_from::Int                    # first residue, in the text of the index
    segment::Int                    # segment of the index
    complement::Bool
    target_length::Int
end
Window(from, length, k, target_length) = Window(from, length, k, 0, 0, false, target_length)
last_residue(w::Window) = w.from + w.length - 1

"What the SSV filter needs of a model; a [`LongTargetProfile`](@ref) has all of it too."
struct SSVModel
    M::Int
    evparam::NTuple{6,Float32}
    bias_b::Int
    tbm_b::Int
    tec_b::Int
    msv_scores::Vector{UInt8}
    max_length::Int
end

"A model prepared for searching long sequences."
struct LongTargetProfile
    p::SearchProfile
    max_length::Int                 # of matches
    # fractions of `max_length` needed to cover the nodes before and after node `k`, at `k + 1`
    prefix::Vector{Float32}
    suffix::Vector{Float32}
    emissions::Matrix{Float32}      # match emission probabilities
end

function LongTargetProfile(hmm::ProfileHMM, bg::Background)
    p = SearchProfile(hmm, bg)
    M = p.M
    share(k) = (mi = transition(p, T_MI, k); mi == 0 ? 1f0 : Float32(1 + trunc(Int, log(1e-7 / Float64(mi)) / log(Float64(transition(p, T_II, k))))))
    prefix, suffix = zeros(Float32, M + 1), zeros(Float32, M + 1)
    for k in 1:(M - 1)
        prefix[k + 1] = share(k)
    end
    total = foldl(+, prefix)
    prefix ./= total
    suffix[M + 1] = prefix[M]
    for k in (M - 1):-1:1
        suffix[k + 1] = suffix[k + 2] + prefix[k]
    end
    for k in 2:(M - 1)
        prefix[k + 1] += prefix[k]
    end
    return LongTargetProfile(p, hmm.max_length, prefix, suffix, match_emissions(p, bg))
end

match_emissions(p::SearchProfile, bg::Background) =
    Float32[match_odds(p, k, x - 1) * bg.f[x] for x in 1:(p.abc.K), k in 1:(p.M)]

"The models of nhmmer's queries."
function long_target_profiles(hmms::Vector{ProfileHMM}, abc::Alphabet, options::SearchOptions)
    return map(hmms) do hmm
        bg = Background(abc)
        model = LongTargetProfile(hmm, bg)
        options.null2 ? settle_odds!(model, bg) : model
    end
end

"What a thread needs to search with a model."
struct LongTargetState
    model::LongTargetProfile
    bg::Background
    adjusted::SearchProfile         # the model with odds relative to the composition of a hit
    windows::Vector{Window}
    gapped_windows::Vector{Window}
end
function LongTargetState(model::LongTargetProfile)
    p = model.p
    fields = (f === :fwd_odds ? copy(p.fwd_odds) : getfield(p, f) for f in fieldnames(SearchProfile))
    return LongTargetState(model, set_filter!(Background(p.abc), p.M, p.composition), SearchProfile(fields...), Window[], Window[])
end

"The order in which HMMER, with `lanes` lanes, comes across node `k`."
striped_order(k, M, lanes) = (Q = nsegments(M, lanes); ((k - 1) % Q, (k - 1) ÷ Q))

# --- SSV ------------------------------------------------------------------------------

"""
Find the ungapped alignments to `dsq[1:L]` with a P-value of at most `F1`, and append them to
`windows`. When one is found, the search continues after its end.
"""
function ssv_windows!(windows::Vector{Window}, model::Union{SSVModel,LongTargetProfile}, bg::Background, dp::Vector{UInt8}, dsq::Ptr{UInt8}, L::Int, F1::Float64)
    p = model isa SSVModel ? model : model.p
    M = p.M
    set_length!(bg, model.max_length)
    tjb = LengthModel(model.max_length).tjb_b
    score = (null_score(bg, model.max_length) + Float32(gumbel_invsurv(F1, p.evparam[1], p.evparam[2])) * LOG2 + 3.0) * SCALE_B
    threshold = ceil_int(score + BASE_B + p.tec_b + tjb) % UInt8
    W = BYTE_LANES
    Q = nsegments(M, W)
    length(dp) < Q * W && resize!(dp, Q * W)
    fill!(dp, 0x00)
    floor_b = BASE_B - tjb - p.tbm_b    # the score of an empty alignment
    bias, xB, high = VecB(p.bias_b % UInt8), VecB(max(floor_b, 0) % UInt8), VecB(threshold)
    i = 1
    GC.@preserve p dp begin
        d = pointer(dp)
        costs = pointer(p.msv_scores)
        cost(k, i) = Int(unsafe_load(costs, (residue(dsq, i) * Q + (k - 1) % Q) * W + (k - 1) ÷ Q + 1))
        while i <= L
            row = costs + residue(dsq, i) * Q * W
            best = VecB(0x00)
            mp = shift_up(vload(VecB, d + (Q - 1) * W), 0x00)
            for q in 0:(Q - 1)
                sv = SIMD.add_saturate(max(mp, xB), bias)
                sv = SIMD.sub_saturate(sv, vload(VecB, row + q * W))
                best = max(best, sv)
                mp = vload(VecB, d + q * W)
                vstore(sv, d + q * W)
            end
            if any(best >= high)
                sc, k = best_node(d, M, Q, W)
                fill!(dp, 0x00)
                # back to the start of the diagonal
                from, start = i, k
                rest = sc
                while rest > floor_b
                    rest -= p.bias_b - cost(start, from)
                    from -= 1
                    start -= 1
                    (from < 1 || start < 1) && break
                end
                from += 1
                start += 1
                # and on, as long as the score improves
                best_sc, to = sc, i
                n, since = i + 1, 0
                for next in (k + 1):(M - 1)
                    n <= L || break
                    sc += p.bias_b - cost(next, n)
                    if sc >= best_sc
                        best_sc, to, since = sc, n, 0
                    else
                        since += 1
                        since == 5 && break
                    end
                    n += 1
                end
                k += to - i
                push!(windows, Window(from, k - start + 1, k, L))
                i = to
            end
            i += 1
        end
    end
    return windows
end

"The best score in a row and its node; of several, the one that HMMER chooses."
function best_node(d::Ptr{UInt8}, M::Int, Q::Int, W::Int)
    sc, node = -1, 0
    for k in 1:M
        x = Int(unsafe_load(d, ((k - 1) % Q) * W + (k - 1) ÷ Q + 1))
        if x > sc || x == sc && striped_order(k, M, 16) < striped_order(node, M, 16)
            sc, node = x, k
        end
    end
    return sc, node
end

# --- Windows --------------------------------------------------------------------------

"""
Widen windows by as much as the rest of the model may need, within a target of length `L`,
and join consecutive ones if the overlap is more than `fraction` of the shorter one.
"""
function extend_and_merge!(windows::Vector{Window}, model::LongTargetProfile, fraction::Float32)
    isempty(windows) && return windows
    for (c, w) in enumerate(windows)
        before = model.max_length * (0.1 + model.prefix[w.k - w.length + 2])
        after = model.max_length * (0.1 + model.suffix[w.k + 1])
        L = w.target_length
        if w.complement
            n = L - w.from + 1
            first = trunc(Int, max(1, n - w.length - after))
            last = trunc(Int, min(L, n + before))
            first, last = L - last, L - first
        else
            first = trunc(Int, max(1, w.from - before))
            last = trunc(Int, min(L, w.from + w.length + after))
        end
        windows[c] = Window(first, last - first + 1, w.k, w.fm_from - (w.from - first), w.segment, w.complement, L)
    end
    kept = 1
    for c in 2:length(windows)
        a, b = windows[kept], windows[c]
        overlap = min(last_residue(a), last_residue(b)) - max(a.from, b.from) + 1
        if a.complement == b.complement && a.segment == b.segment && Float32(overlap) / Float32(min(a.length, b.length)) > fraction
            first, last = min(a.from, b.from), max(last_residue(a), last_residue(b))
            windows[kept] = Window(first, last - first + 1, a.k, a.fm_from - (a.from - first), a.segment, a.complement, a.target_length)
        else
            windows[kept += 1] = b
        end
    end
    return resize!(windows, kept)
end

"Split windows that are too long for the numeric range of Forward. The pieces go last."
function split_long!(windows::Vector{Window}, max_length::Int)
    shift = MAX_WINDOW - min(MAX_WINDOW ÷ 2, max_length)
    c = 1
    while c <= length(windows)
        w = windows[c]
        if w.length > MAX_WINDOW
            windows[c] = Window(w.from, MAX_WINDOW, w.k, w.target_length)
            from, rest = w.from, w.length
            while true
                from += shift
                rest -= shift
                push!(windows, Window(from, min(MAX_WINDOW, rest), 0, w.target_length))
                rest > MAX_WINDOW || break
            end
        end
        c += 1
    end
    return windows
end

# --- The pipeline ---------------------------------------------------------------------

"Where a piece of sequence that goes through the pipeline comes from."
struct Origin
    index::Int                      # number of the target
    name::String
    acc::String
    desc::String
    start::Int                      # coordinate of the first residue
    complement::Bool                # whether coordinates decrease from there
    length::Int                     # of the whole target
end

"""
    search_long_target!(hits, ws, st, dsq, origin, options, counts)

Search the digital sequence `dsq` for matches to the model of `st`, and append a hit for each.
Call with subnormals flushed to zero.
"""
function search_long_target!(hits::Vector{Hit}, ws::Workspace, st::LongTargetState, dsq::AbstractVector{UInt8}, origin::Origin, options::SearchOptions, counts::SearchCounts)
    L = length(dsq)
    L == 0 && return hits
    windows = empty!(st.windows)
    GC.@preserve dsq ssv_windows!(windows, st.model, st.bg, ws.bytes, pointer(dsq), L, options.F1)
    return search_windows!(hits, ws, st, windows, dsq, origin, options, counts)
end

"Search the windows that the SSV filter found."
function search_windows!(hits::Vector{Hit}, ws::Workspace, st::LongTargetState, windows::Vector{Window}, dsq::AbstractVector{UInt8}, origin::Origin, options::SearchOptions, counts::SearchCounts)
    extend_and_merge!(windows, st.model, 0f0)
    for w in windows
        search_window!(hits, ws, st, view(dsq, (w.from):last_residue(w)), w.from, origin, options, counts)
    end
    return hits
end

"Pass a window of a target, which starts at its residue `from`, through the rest of the filters."
function search_window!(hits::Vector{Hit}, ws::Workspace, st::LongTargetState, dsq::AbstractVector{UInt8}, from::Int, origin::Origin, options::SearchOptions, counts::SearchCounts)
    model, bg = st.model, st.bg
    p = model.p
    L = length(dsq)
    msv_mu, msv_lambda, vit_mu, vit_lambda, _, _ = p.evparam
    set_length!(bg, L)
    null_sc = null_score(bg, L)
    GC.@preserve dsq begin
        x = pointer(dsq)
        msv_sc = msv_score(p, LengthModel(L), ws.bytes, x, L)
        Float32(gumbel_surv(Float64(msv_sc - null_sc) / LOG2, msv_mu, msv_lambda)) > options.F1 && return
        counts.msv += L
        bias = 0f0
        if options.bias_filter
            bias = filter_score(bg, dsq) - null_sc
            filter_sc = null_sc + bias * (Float32(min(L, BIAS_LENGTH_SSV)) / Float32(L))
            gumbel_surv(Float32((msv_sc - filter_sc) / LOG2), msv_mu, msv_lambda) > options.F1 && return
        end
        counts.bias += L

        n = min(L, model.max_length)
        set_length!(bg, n)
        filter_sc = scaled_bias(null_score(bg, n), bias, BIAS_LENGTH_VITERBI, L)
        lm = LengthModel(n)
        score = (filter_sc + LOG2 * Float32(gumbel_invsurv(options.F2, vit_mu, vit_lambda)) + 3.0) * SCALE_W
        threshold = ceil_int(score + 500 - lm.move_w + BASE_W) % Int16
        windows = empty!(st.gapped_windows)
        viterbi_score(p, lm, ws.words, x, L, Int(threshold), windows)
    end
    extend_and_merge!(windows, model, 0.5f0)
    split_long!(windows, model.max_length)
    overlap = 0 # with the previous window, if that one passed
    for (c, w) in enumerate(windows)
        counts.viterbi += w.length
        c > 1 && (counts.viterbi -= max(0, last_residue(windows[c - 1]) + 1 - w.from))
        part = view(dsq, (w.from):last_residue(w))
        passed = find_hits!(hits, ws, st, part, from + w.from - 1, overlap, origin, options, counts)
        overlap = passed && c < length(windows) ? max(0, last_residue(w) + 1 - windows[c + 1].from) : 0
    end
    return
end

"`ceil(x)`, or the least integer if `x` is out of range (when a filter passes everything), as in C."
ceil_int(x) = abs(x) < 2.0^31 ? ceil(Int32, x) : typemin(Int32)

"The bias filter's score, with the bias scaled down in windows longer than `limit`."
scaled_bias(null_sc::Float32, bias::Float32, limit::Int, L::Int) =
    Float32(null_sc + bias * Float64(Float32(min(L, limit)) / Float32(L)))

"Add the hits in a window that starts at residue `from`. Returns whether it passes the Forward filter."
function find_hits!(hits::Vector{Hit}, ws::Workspace, st::LongTargetState, dsq::AbstractVector{UInt8}, from::Int, overlap::Int, origin::Origin, options::SearchOptions, counts::SearchCounts)
    model, bg = st.model, st.bg
    p = model.p
    L = length(dsq)
    tau, lambda = Float64(p.evparam[5]), Float64(p.evparam[6])
    set_length!(bg, L)
    null_sc = null_score(bg, L)
    bias = options.bias_filter ? filter_score(bg, dsq) - null_sc : 0f0
    lm = LengthModel(L)
    GC.@preserve dsq begin
        x = pointer(dsq)
        fwd_sc = forward!(ws.fwd_parser, p, lm, x, L, Val(false))
        filter_sc = scaled_bias(null_sc, bias, BIAS_LENGTH_FORWARD, L)
        exp_surv(Float32((fwd_sc - filter_sc) / LOG2), tau, lambda) > options.F3 && return false
        counts.forward += L - overlap
        backward!(ws.bck_parser, ws.fwd_parser, p, lm, x, L, Val(false))
    end
    sq = Sequence(origin.name, Vector{UInt8}(dsq), p.abc; origin.acc, origin.desc)
    found = find_domains!(ws, p, lm, sq) do i, j, _
        rescore_envelope!(ws, st, sq, i, j, options.null2)
    end
    isnothing(found) && return true
    W = model.max_length
    for d in found.domains
        envelope = d.env_to - d.env_from + 1
        aligned = d.alignment.seq_to - d.alignment.seq_from + 1
        aligned < MIN_ALIGNMENT && continue
        # the score was for a target as long as the envelope; make it one of length W
        longest = max(W, envelope)
        sc = Float32(d.envelope_score - 2 * log(2.0 / (envelope + 2)))
        sc = Float32(sc + 2 * log(2.0 / (W + 2)))
        sc = Float32(sc - (envelope - aligned) * log(Float64(Float32(envelope) / Float32(envelope + 2))))
        sc = Float32(sc + (longest - aligned) * log(Float64(Float32(W) / Float32(W + 2))))
        set_length!(bg, longest)
        d.score = Float32((sc - null_score(bg, longest)) / LOG2)
        d.bias = d.correction * LOG2R
        d.log_pvalue = exp_logsurv(d.score, tau, lambda)
        place!(d, origin, from)
        push!(hits, Hit(
            origin.index, origin.name, origin.acc, origin.desc, d.score, d.bias, d.log_pvalue,
            0.0, 1, 1f0, 1, 0, 0, 1, [d], false, false,
        ))
    end
    return true
end

"Convert the coordinates of a domain from those of a window that starts at residue `from`."
function place!(d::Domain, origin::Origin, from::Int)
    at(i) = origin.complement ? origin.start - (from + i - 2) : origin.start + (from + i - 2)
    d.env_from, d.env_to = at(d.env_from), at(d.env_to)
    a = d.alignment
    d.alignment = Alignment(
        a.hmm_name, a.hmm_from, a.hmm_to, a.model_length, a.seq_name, at(a.seq_from), at(a.seq_to), origin.length,
        a.model, a.match, a.sequence, a.posterior, a.rf, a.cs,
    )
    return d
end

# --- Scores relative to the composition of each hit -----------------------------------

"Make the odds of `st.adjusted` relative to a background closer to the composition of `dsq[i:j]`."
function adjust_odds!(st::LongTargetState, dsq::Vector{UInt8}, i::Int, j::Int)
    p, emissions = st.adjusted, st.model.emissions
    abc = p.abc
    K = abc.K
    composition = zeros(Float32, K + 1)
    for pos in i:j
        count_residue!(composition, abc, dsq[pos], 1f0)
    end
    composition = normalize!(composition[1:K])
    w = Float32(25.0 / clamp(length(dsq), 50, 100)) # weight of the usual background
    f = Float32[w * st.bg.f[x] + (1.0 - w) * composition[x] for x in 1:K]
    return set_odds!(p, emissions, f)
end

"Set the match odds of a profile to those of its `emissions` relative to the background `f`."
function set_odds!(p::SearchProfile, emissions::Matrix{Float32}, f::Vector{Float32})
    abc, M, mm = p.abc, p.M, p.hmm.mm
    K, Kp = abc.K, abc.Kp
    sc = Vector{Float32}(undef, Kp)
    Q = nsegments(M, 4)
    for k in 1:M
        fill!(sc, -Inf32)
        masked = !isnothing(mm) && mm[k] == UInt8('m')
        for x in 1:K
            sc[x] = masked ? 0f0 : Float32(log(Float64(emissions[x, k]) / f[x]))
        end
        expect_scores!(sc, abc, f)
        q, z = (k - 1) % Q, (k - 1) ÷ Q
        for x in 1:Kp
            p.fwd_odds[4 * (Q * (x - 1) + q) + z + 1] = approx_exp(sc[x])
        end
    end
    return p
end

"""
Make the odds of a model those that C has after the first alignment. There they are recomputed
after every alignment, which changes the last bit of a few of them, once.
"""
function settle_odds!(model::LongTargetProfile, bg::Background)
    p = set_odds!(model.p, model.emissions, bg.f)
    model.emissions .= match_emissions(p, bg)
    return model
end

"""
Align the envelope `i:j`, narrowed to the surroundings of its alignment. With `adjust`, the
scores are relative to the composition of the envelope, and the correction is the difference
that this makes.
"""
function rescore_envelope!(ws::Workspace, st::LongTargetState, sq::Sequence, i::Int, j::Int, adjust::Bool)
    plain = st.model.p
    function pass(i, j)
        p = adjust ? adjust_odds!(st, sq.residues, i, j) : plain
        return align_domain!(ws, p, LengthModel(j - i + 1, false), sq, i, j, true)
    end
    d = pass(i, j)
    isnothing(d) && return nothing
    a = d.alignment
    if i < a.seq_from - ENVELOPE_MARGIN || j > a.seq_to + ENVELOPE_MARGIN
        i, j = max(i, a.seq_from - ENVELOPE_MARGIN), min(j, a.seq_to + ENVELOPE_MARGIN)
        d = pass(i, j)
        isnothing(d) && return nothing
    end
    d.correction = 0f0
    if adjust
        dsq = sq.residues
        sc = GC.@preserve dsq forward!(ws.fwd, plain, LengthModel(j - i + 1, false), pointer(dsq, i), j - i + 1, Val(true))
        d.correction = sc - min(sc, d.envelope_score)
        d.envelope_score = min(sc, d.envelope_score)
    end
    return d
end
