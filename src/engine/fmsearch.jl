# The first filter of nhmmer, for databases with FM-indexes.
#
# Instead of comparing the model to the whole text, all strings of up to 15 residues that may be
# part of a good diagonal are enumerated, letter by letter, and looked up in the index.

"A model, as the search for seeds needs it."
struct SeedModel
    M::Int
    options::SeedOptions
    scores::Matrix{Float32}         # [residue + 1, node], in nats
    consensus::Vector{UInt8}
    # best score of up to 10 more residues after, and before, each node
    after::Matrix{Float32}
    before::Matrix{Float32}
    threshold::Float32              # score of seeds
    density::Float32
    drop::Float32
end

function SeedModel(p::SearchProfile, options::SeedOptions, seed::Integer)
    M, abc = p.M, p.abc
    scores = p.logodds.msc[1:(abc.K), :]
    rng = KnuthRNG(seed)
    consensus = map(codeunits(String(copy(p.hmm.consensus)))) do c
        x = abc.inmap[c + 1]
        x > abc.K ? UInt8(rand_roll(rng, abc.K)) : x
    end
    # of residues of any kind
    best = [maximum(x -> isresidue(abc, x) ? p.logodds.msc[x + 1, k] : 0f0, 0:(abc.Kp - 1); init=0f0) for k in 1:M]
    after, before = zeros(Float32, 10, M), zeros(Float32, 10, M)
    for k in 1:(M - 1)
        sc_after = sc_before = 0f0
        for j in 1:10
            k + j <= M && (sc_after += best[k + j])
            M - k - j + 1 >= 1 && (sc_before += best[M - k - j + 1])
            after[j, k] = sc_after
            before[j, M - k] = sc_before
        end
    end
    # Aim for a lower score if the model cannot give good ones. The square root is a proxy for
    # the length of the longest substring in common with a target.
    total = foldl((sum, k) -> sum + maximum(view(scores, :, k); init=0f0), 1:M; init=0f0)
    achievable = max(5f0, Float32(total / sqrt(Float64(M))))
    ratio = Float32(min(achievable / 7.0, 1.0))
    return SeedModel(
        M, options, scores, consensus, after, before,
        Float32(LOG2 * options.sc_thresh) * ratio, LOG2 * options.sc_density, LOG2 * options.drop_lim,
    )
end

"Residues `n:n+length-1` of the text, which count from 0, along the nodes from `k`."
struct Diagonal
    n::Int
    k::Int
    length::Int
    complement::Bool
    score::Float32
end

"A diagonal that may still become a seed."
struct Candidate
    k::Int32
    score::Float32
    best::Float32
    best_length::Int32              # when `best`, or a score close to it, was last seen
    positive::Int32                 # consecutive positive scores until now
    most_positive::Int32
    consensus::Int32                # consecutive matches to the consensus
    forward::Bool                   # along the model
    complement::Bool
end

"Suffixes `lower:upper` start with a string."
struct Interval
    lower::Int
    upper::Int
end
Base.isempty(i::Interval) = i.lower > i.upper

complementary(c::Int) = 3 - c

"The seeds that start with residue `c` and, if `rightward`, grow to the right in the text."
function find_seeds(block::FMBlock, model::SeedModel, strand::Symbol, c::Int, rightward::Bool)
    seeds = Diagonal[]
    M = model.M
    reversed = block.reversed
    interval = Interval(reversed.starts[c + 1], last_rank(reversed, c))
    isempty(interval) && return seeds
    candidates = Candidate[]
    for k in 1:M, complement in (false, true)
        strand === (complement ? :watson : :crick) && continue
        x = complement ? complementary(c) : c
        sc = model.scores[x + 1, k]
        sc > 0 || continue
        forward = rightward != complement
        # not so close to the end of the model that the seed cannot grow
        (forward ? k < M - 3 : k > 4) || continue
        push!(candidates, Candidate(k, sc, sc, 1, 1, 1, c == model.consensus[k], forward, complement))
    end
    grow_seeds!(seeds, block, model, candidates, 1:length(candidates), 2, rightward, interval, interval)
    return seeds
end

"""
Extend by one residue the string of length `depth - 1` that matches the given candidates. Its
suffixes in the reversed text are `found`; if it grows leftward, those of the string in the
direct text are `steps`.
"""
function grow_seeds!(
    seeds::Vector{Diagonal}, block::FMBlock, model::SeedModel, candidates::Vector{Candidate}, current::UnitRange{Int},
    depth::Int, rightward::Bool, found::Interval, steps::Interval,
)
    o = model.options
    last_candidate = last(current)
    index = rightward ? block.reversed : block.direct
    below = occurrences(index, steps.lower)
    upto = occurrences(index, steps.upper + 1)
    for c in 0:3
        next_steps = Interval(index.starts[c + 1] + below[c + 1], index.starts[c + 1] + upto[c + 1] - 1)
        isempty(next_steps) && continue
        if rightward
            next_found = next_steps
        else
            # if the text starts with the string, its copy before the `$` of the reversed text goes first
            lower = found.lower + (steps.lower <= index.terminal <= steps.upper)
            for x in 1:c
                lower += upto[x] - below[x]
            end
            next_found = Interval(lower, lower + upto[c + 1] - below[c + 1] - 1)
        end
        resize!(candidates, last_candidate)
        for i in current
            a = candidates[i]
            k = a.k + (a.forward ? 1 : -1)
            x = a.complement ? complementary(c) : c
            step = @inbounds model.scores[x + 1, k]
            sc = a.score + step
            positive = step > 0 ? a.positive + 1 : 0
            consensus = x == @inbounds(model.consensus[k]) ? a.consensus + 1 : 0
            if sc >= model.threshold || o.consens_match > 0 && consensus == o.consens_match
                add_seeds!(seeds, block, next_found, k, depth, a)
            elseif !(
                sc <= 0 || depth == o.max_depth || k == (a.forward ? model.M : 1) ||
                depth == a.best_length + o.drop_max_len || # too long without progress
                depth > 4 && depth > consensus && sc / Float32(depth) < model.density ||
                # too late for enough positive scores in a row; if they are at the end, the
                # search in the other direction finds the seed
                a.most_positive < o.req_pos && o.req_pos - positive == o.max_depth - depth + 1 ||
                # cannot reach the threshold
                depth > o.max_depth - 10 &&
                    sc + (a.forward ? model.after[o.max_depth - depth, k] : model.before[o.max_depth - depth, k - 1]) < model.threshold
            )
                better = sc > a.best
                peak = better || sc >= a.best - model.drop
                push!(candidates, Candidate(
                    k, sc, better ? sc : a.best, peak ? depth : a.best_length, positive, max(positive, a.most_positive),
                    consensus, a.forward, a.complement,
                ))
            end
        end
        if length(candidates) > last_candidate
            grow_seeds!(seeds, block, model, candidates, (last_candidate + 1):length(candidates), depth + 1, rightward, next_found, next_steps)
        end
    end
    return
end

"Add a seed for each place of the text with the string, which ends at node `k`."
function add_seeds!(seeds::Vector{Diagonal}, block::FMBlock, found::Interval, k::Integer, depth::Int, a::Candidate)
    first_node = a.forward ? k - depth + 1 : k
    for rank in (found.lower):(found.upper)
        at = locate(block, rank)
        n = a.complement ? at : block.reversed.N - at - depth - 1
        push!(seeds, Diagonal(n, first_node, depth, a.complement, 0f0))
    end
end

"Sort seeds, and join those that overlap or are closer than `gap` residues on the same diagonal."
function merge_seeds!(seeds::Vector{Diagonal}, gap::Int)
    isempty(seeds) && return seeds
    sort!(seeds; by=s -> (s.complement, s.n - s.k, s.k))
    kept = 1
    for c in 2:length(seeds)
        a, b = seeds[kept], seeds[c]
        if a.complement == b.complement && a.n - a.k == b.n - b.k && b.n + b.length < a.n + a.length + gap
            seeds[kept] = Diagonal(a.n, a.k, max(a.length, b.n + b.length - a.n), a.complement, 0f0)
        else
            seeds[kept += 1] = b
        end
    end
    return resize!(seeds, kept)
end

"The best diagonal around a seed."
function extend_seed(block::FMBlock, model::SeedModel, seed::Diagonal, abc::Alphabet, dsq::Vector{UInt8})
    extra = max(10, model.options.ssv_length - seed.length)
    k_from = max(1, seed.k - extra + 1)
    k_to = min(model.M, seed.k + seed.length + extra - 1)
    from, to = seed.n - (seed.k - k_from), seed.n + (k_to - seed.k)
    last_position = block.reversed.N - 2
    if from < 0
        k_from -= from
        from = 0
    end
    if to > last_position
        k_to -= to - last_position
        to = last_position
    end
    read_text!(dsq, block, from, to - from + 1, seed.complement, abc; ambiguities=false)
    sc = best = 0f0
    start = best_start = 1
    best_end = 0
    for (i, k) in enumerate(k_from:k_to)
        sc += model.scores[dsq[i] + 1, k]
        if sc < 0
            sc = 0f0
            start = i + 1
        elseif sc > best
            best, best_start, best_end = sc, start, i
        end
    end
    return Diagonal(from + best_start - 1, k_from + best_start - 1, best_end - best_start + 1, seed.complement, best)
end

position_in_text(s::DatabaseSegment) = s.position
position_in_text(position::Int) = position

"""
Add the windows for a diagonal, one for each segment that it goes through. On the reverse
strand, windows count from the first residue as 0.

HMMER 3.4 keeps only one segment, and misses some hits at the ends of sequences.
"""
function add_windows!(windows::Vector{Window}, block::FMBlock, segments::Vector{DatabaseSegment}, d::Diagonal)
    from = d.complement ? block.reversed.N - 1 - (d.n + d.length) : d.n
    to = from + d.length - 1
    s = searchsortedlast(view(segments, block.segments), from; by=position_in_text) + first(block.segments) - 1
    while s <= last(block.segments) && segments[s].position <= to
        segment = segments[s]
        a, b = max(from, segment.position), min(to, segment.position + segment.length - 1)
        if a <= b
            skipped = d.complement ? to - b : a - from
            start = d.complement ? segment.position + segment.length - 1 - b : a - segment.position + 1
            len = b - a + 1
            push!(windows, Window(start, len, d.k + skipped + len - 1, d.n + skipped, s, d.complement, segment.length))
        end
        s += 1
    end
    return windows
end

"Score that a diagonal needs to pass the first filter, without the cost of entering and leaving the model."
function diagonal_threshold(model::LongTargetProfile, bg::Background, F1::Float64)
    p, W = model.p, model.max_length
    set_length!(bg, W)
    loop = log32(Float32(W) / Float32(W + 3)) * W
    move = log32(3f0 / Float32(W + 3))
    entry = log32(2f0 / (Float32(p.M) * Float32(p.M + 1)))
    score = Float32(gumbel_invsurv(F1, p.evparam[1], p.evparam[2])) * LOG2 + null_score(bg, W)
    return Float32(score - (move + loop + move + entry + log32(0.5f0)))
end

"The windows of a block for the next filters, given all its seeds."
function seed_windows(block::FMBlock, segments::Vector{DatabaseSegment}, model::LongTargetProfile, bg::Background, seed_model::SeedModel, seeds::Vector{Diagonal}, F1::Float64)
    windows = Window[]
    threshold = diagonal_threshold(model, bg, F1)
    dsq = UInt8[]
    for seed in merge_seeds!(seeds, seed_model.options.ssv_length)
        d = extend_seed(block, seed_model, seed, model.p.abc, dsq)
        d.score >= threshold && d.length > 0 && add_windows!(windows, block, segments, d)
    end
    return extend_and_merge!(windows, model, 0f0)
end

# --- The search -----------------------------------------------------------------------

# Windows to search at a time
const WINDOW_BATCH = 64

"""
Search the blocks of a database one after another. The work on each of them is divided between
threads: first by the first letter of the seeds, then by windows.
"""
function search_dna_batch(hmms, db::FMDatabase, options::DNAOptions, threads::Int)
    abc = first(hmms).abc
    search = options.search
    models = long_target_profiles(hmms, abc, options.search)
    seed_models = [SeedModel(model.p, options.seeds, search.seed) for model in models]
    hits = [Hit[] for _ in hmms]
    counts = [SearchCounts() for _ in hmms]
    seconds = zeros(length(hmms))
    lengths = Dict{Int,Int}() # of the sequences
    foreach(s -> lengths[s.target] = s.start + s.length - 1, db.segments)
    pool = Channel{Any}(threads)
    foreach(_ -> put!(pool, (Workspace(search.seed), LongTargetState.(models), UInt8[])), 1:threads)
    started = time()
    # call f(state, item) for all items, and return its results by model
    function share_out(f, items)
        results = Vector{Any}(undef, length(items))
        parallel_foreach(() -> take!(pool), length(items), threads; finish=s -> put!(pool, s)) do state, i
            t = time_ns()
            results[i] = with_flush_to_zero(() -> f(state, items[i]))
            results[i] = (results[i], (time_ns() - t) / 1e9)
        end
        for (item, (_, elapsed)) in zip(items, results)
            seconds[first(item)] += elapsed
        end
        return first.(results)
    end
    each_block(db) do block
        block.reversed.N > 1 || return
        starts = [(m, c, rightward) for m in eachindex(hmms) for rightward in (true, false) for c in 0:3]
        seeds = share_out(starts) do _, (m, c, rightward)
            find_seeds(block, seed_models[m], options.strand, c, rightward)
        end
        windows = share_out([(m,) for m in eachindex(hmms)]) do (_, states, _), (m,)
            seed_windows(block, db.segments, models[m], states[m].bg, seed_models[m], reduce(vcat, seeds[(8m - 7):(8m)]), search.F1)
        end
        batches = [(m, batch) for m in eachindex(hmms) for batch in Iterators.partition(windows[m], WINDOW_BATCH)]
        found = share_out(batches) do (ws, states, dsq), (m, batch)
            h, n = Hit[], SearchCounts()
            for w in batch
                s = db.segments[w.segment]
                read_text!(dsq, block, w.fm_from, w.length, w.complement, abc; ambiguities=true)
                start = w.complement ? s.start + s.length - 1 : s.start
                origin = Origin(s.target, s.name, s.acc, s.desc, start, w.complement, lengths[s.target])
                search_window!(h, ws, states[m], dsq, w.from + w.complement, origin, search, n)
            end
            return h, n
        end
        for ((m, _), (h, n)) in zip(batches, found)
            append!(hits[m], h)
            add!(counts[m], n)
        end
    end
    elapsed = time() - started
    total = sum(seconds)
    return map(eachindex(hmms)) do m
        c = counts[m]
        c.sequences = isempty(db.segments) ? 0 : last(db.segments).target
        c.residues = 2 * db.residues # as nhmmer, for any choice of strands
        c.models, c.nodes = 1, hmms[m].M
        DNASearchResult(hmms[m], hits[m], c, options, seconds[m], total > 0 ? elapsed * seconds[m] / total : 0.0)
    end
end
