# The unit tests in HMMER's and Easel's C sources, for the parts that this package has. They
# compare the vectorized kernels to plain implementations, on random models and sequences.
#
# Not here: tests of memory management, serialization, SSI indices, and other internals of the C
# code.

using Test: @test, @testset
import HMMER
using HMMER: AMINO, DNA, RNA, Background, DPMatrix, LengthModel, LogOdds, MSA, ProfileHMM, SearchProfile, State, Trace,
    MD, T_BM, T_MM, T_IM, T_DM, T_MD, T_MI, T_II, T_DD, X_N, X_J, X_C
using Main.HMMERSampling: emit_core, emit_profile, random_residues, sample_hmm

const State_M, State_D, State_I = 0, 1, 2 # for `HMMER.cell`

# --- Reference implementations --------------------------------------------------------

log_sum(a, b) = a == b == -Inf ? -Inf : max(a, b) + log1p(exp(-abs(a - b)))

"""
Scores of all alignments of `dsq` to the local profile, in double precision: their maximum
(Viterbi) if `add` is `max`, or their sum (Forward) if it is `log_sum`. `special` has the scores
of the transitions `loop`, `move`, `e_loop` and `e_move`.
"""
function align_all(add, lo::LogOdds, special, dsq; backward = false)
    backward && return align_all_backward(add, lo, special, dsq)
    (; loop, move, e_loop, e_move) = special
    M, L = lo.M, length(dsq)
    t(a, k) = Float64(lo.tsc[a + 1, k + 1])
    m, d, ins = (fill(-Inf, M + 1, L + 1) for _ in 1:3)
    n, b, e, j, c = (fill(-Inf, L + 1) for _ in 1:5)
    n[1] = 0
    b[1] = move
    for i in 2:(L + 1)
        x = dsq[i - 1] + 1
        for k in 1:M
            m[k + 1, i] = lo.msc[x, k] + add(
                add(m[k, i - 1] + t(T_MM, k - 1), ins[k, i - 1] + t(T_IM, k - 1)),
                add(d[k, i - 1] + t(T_DM, k - 1), b[i - 1] + t(T_BM, k - 1)),
            )
            k < M && (ins[k + 1, i] = add(m[k + 1, i - 1] + t(T_MI, k), ins[k + 1, i - 1] + t(T_II, k)))
            d[k + 1, i] = add(m[k, i] + t(T_MD, k - 1), d[k, i] + t(T_DD, k - 1))
            e[i] = add(e[i], add(m[k + 1, i], d[k + 1, i]))
        end
        j[i] = add(j[i - 1] + loop, e[i] + e_loop)
        c[i] = add(c[i - 1] + loop, e[i] + e_move)
        n[i] = n[i - 1] + loop
        b[i] = add(n[i], j[i]) + move
    end
    return (; score = c[end] + move, m, d, i = ins, n, b, e, j, c)
end

function align_all_backward(add, lo::LogOdds, special, dsq)
    (; loop, move, e_loop, e_move) = special
    M, L = lo.M, length(dsq)
    t(a, k) = Float64(lo.tsc[a + 1, k + 1])
    m, d, ins = (fill(-Inf, M + 2, L + 2) for _ in 1:3)
    n, b, e, j, c = (fill(-Inf, L + 2) for _ in 1:5)
    for i in (L + 1):-1:1
        emit(k) = i > L || k > M ? -Inf : Float64(lo.msc[dsq[i] + 1, k]) + m[k + 1, i + 1]
        b[i] = mapreduce(k -> emit(k) + t(T_BM, k - 1), add, 1:M)
        c[i] = i > L ? move : c[i + 1] + loop
        j[i] = add(j[i + 1] + loop, b[i] + move)
        n[i] = add(n[i + 1] + loop, b[i] + move)
        e[i] = add(j[i] + e_loop, c[i] + e_move)
        i == 1 && break
        for k in M:-1:1
            inserted = k < M ? ins[k + 1, i + 1] : -Inf
            to(a) = k < M ? t(a, k) : -Inf
            m[k + 1, i] = add(add(emit(k + 1) + to(T_MM), inserted + to(T_MI)), add(d[k + 2, i] + to(T_MD), e[i]))
            d[k + 1, i] = add(add(emit(k + 1) + to(T_DM), d[k + 2, i] + to(T_DD)), e[i])
            k < M && (ins[k + 1, i] = add(emit(k + 1) + to(T_IM), inserted + to(T_II)))
        end
    end
    return (; score = n[1], m, d, i = ins, n, b, e, j, c)
end

log_special(lm::LengthModel) =
    (; loop = log(lm.loop), move = log(lm.move), e_loop = log(lm.e_loop), e_move = log(lm.e_move))

"Posterior probabilities that residue `i` is emitted by each state: `m`, `i`, `n`, `j`, `c`."
function decode(lo, special, dsq)
    f, b = align_all(log_sum, lo, special, dsq), align_all(log_sum, lo, special, dsq; backward = true)
    L = length(dsq)
    columns = 2:(L + 1)
    main(s) = exp.(f[s][2:end, columns] .+ b[s][2:(lo.M + 1), columns] .- f.score)
    flank(s) = exp.(f[s][1:L] .+ special.loop .+ b[s][columns] .- f.score)
    return (; m = main(:m), i = main(:i), n = flank(:n), j = flank(:j), c = flank(:c))
end

"Score of a state path: the sum of all its transitions and emissions."
function path_score(tr::Trace, lo::LogOdds, special, dsq)
    transitions = Dict(
        (State.M, State.M) => T_MM, (State.M, State.I) => T_MI, (State.M, State.D) => T_MD, (State.I, State.M) => T_IM,
        (State.I, State.I) => T_II, (State.D, State.M) => T_DM, (State.D, State.D) => T_DD,
    )
    s = 0.0
    for z in 1:length(tr)
        st = tr.st[z]
        st == State.M && (s += lo.msc[dsq[tr.i[z]] + 1, tr.k[z]])
        z == length(tr) && break
        next = tr.st[z + 1]
        if haskey(transitions, (st, next))
            s += lo.tsc[transitions[(st, next)] + 1, tr.k[z] + 1]
        elseif st == State.B
            s += lo.tsc[T_BM + 1, tr.k[z + 1]]
        elseif st == State.E
            s += next == State.J ? special.e_loop : special.e_move
        elseif st in (State.N, State.J, State.C)
            s += next == st ? special.loop : special.move
        end
    end
    return s
end

"Whether a path emits all residues in order, and only goes between states that are connected."
function isvalid_path(tr::Trace, M, L)
    next_states = Dict(
        State.S => (State.N,), State.N => (State.N, State.B), State.B => (State.M,), State.M => (State.M, State.I, State.D, State.E),
        State.I => (State.M, State.I), State.D => (State.M, State.D, State.E), State.E => (State.J, State.C),
        State.J => (State.J, State.B), State.C => (State.C, State.T),
    )
    first(tr.st) == State.S && last(tr.st) == State.T || return false
    filter(>(0), tr.i) == 1:L || return false
    return all(1:(length(tr) - 1)) do z
        a, b, k, k2 = tr.st[z], tr.st[z + 1], tr.k[z], tr.k[z + 1]
        b in next_states[a] && (b in (State.M, State.D, State.I) ? 1 <= k2 <= M : k2 == 0) &&
            (a in (State.M, State.D, State.I) && b in (State.M, State.D) ? k2 == k + 1 : b == State.I ? k2 == k < M : true)
    end
end

# --- Helpers to call the kernels ------------------------------------------------------

function prepare(rng, M, abc; kws...)
    hmm = sample_hmm(rng, M, abc; kws...)
    return hmm, SearchProfile(hmm, Background(abc))
end

"Call a kernel with a pointer to the sequence."
kernel(f, dsq) = HMMER.with_flush_to_zero(() -> GC.@preserve dsq f(pointer(dsq), length(dsq)))

forward(p, lm, dsq, full = Val(true)) = (ox = DPMatrix(); (ox, kernel((ptr, L) -> HMMER.forward!(ox, p, lm, ptr, L, full), dsq)))
backward(fwd, p, lm, dsq, full = Val(true)) =
    (ox = DPMatrix(); (ox, kernel((ptr, L) -> HMMER.backward!(ox, fwd, p, lm, ptr, L, full), dsq)))
function posteriors(p, lm, dsq)
    fwd, _ = forward(p, lm, dsq)
    bck, _ = backward(fwd, p, lm, dsq)
    pp = DPMatrix()
    @test HMMER.with_flush_to_zero(() -> HMMER.decode!(pp, fwd, bck, lm))
    return pp
end
main_states(ox, state, L) = [HMMER.cell(ox, state, i, k) for k in 1:(ox.M), i in 1:L]

"Random models of several sizes and sequences for them, as in the tests of the kernels in `impl_sse/`."
function foreach_comparison(f, rng)
    for abc in (AMINO, DNA), (M, L, N) in ((145, 200, 20), (1, 200, 10), (145, 1, 10), (1, 1, 10), (16, 64, 10), (33, 64, 10))
        hmm, p = prepare(rng, M, abc)
        for _ in 1:N
            f(hmm, p, random_residues(rng, abc, L))
        end
    end
    return
end

# --- Search kernels -------------------------------------------------------------------

@testset "MSV filter" begin # msvfilter.c
    rng = HMMER.MersenneRNG(42)
    foreach_comparison(rng) do hmm, p, dsq
        L = length(dsq)
        # the same model with scores rounded to bytes, and only the transitions of MSV
        msc = Float32.(-Int.(HMMER.biased_byte.(p.logodds.msc, p.bias_b)) .+ p.bias_b)
        lo = LogOdds(p.M, p.abc, fill(-Inf32, size(p.logodds.tsc)), msc)
        lo.tsc[T_BM + 1, 1:(p.M)] .= -p.tbm_b
        lo.tsc[T_MM + 1, 2:(p.M)] .= 0
        lm = LengthModel(L)
        special = (; loop = 0.0, move = -lm.tjb_b, e_loop = -p.tec_b, e_move = -p.tec_b)
        expected = align_all(max, lo, special, dsq).score / HMMER.SCALE_B - 3
        # scores are not below that of a path without residues in the model
        lowest = -(2lm.tjb_b + p.tbm_b + p.tec_b) / HMMER.SCALE_B - 3
        score = kernel((ptr, L) -> HMMER.msv_score(p, lm, UInt8[], ptr, L), dsq)
        @test isinf(score) ? expected > 5 : isapprox(score, max(expected, lowest); atol = 0.001)
    end
end

@testset "Viterbi filter" begin # vitfilter.c
    rng = HMMER.MersenneRNG(42)
    foreach_comparison(rng) do hmm, p, dsq
        words(x) = x == -Inf32 ? -Inf32 : Float32(HMMER.word(x))
        tsc = words.(p.logodds.tsc)
        tsc[T_II + 1, :] .= min.(tsc[T_II + 1, :], -1) # as in the filter
        lo = LogOdds(p.M, p.abc, tsc, words.(p.logodds.msc))
        lm = LengthModel(length(dsq))
        e = HMMER.word(log(0.5f0))
        special = (; loop = 0.0, move = Float64(lm.move_w), e_loop = Float64(e), e_move = Float64(e))
        expected = align_all(max, lo, special, dsq).score / HMMER.SCALE_W - 3
        score = kernel((ptr, L) -> HMMER.viterbi_score(p, lm, Int16[], ptr, L), dsq)
        @test isinf(score) ? expected > 30 : isapprox(score, expected; atol = 0.001)
    end
end

@testset "Forward and Backward" begin # fwdback.c
    rng = HMMER.MersenneRNG(42)
    foreach_comparison(rng) do hmm, p, dsq
        for lm in (LengthModel(length(dsq)), LengthModel(length(dsq), false))
            fwd, score = forward(p, lm, dsq)
            _, score2 = backward(fwd, p, lm, dsq)
            parser, score3 = forward(p, lm, dsq, Val(false))
            _, score4 = backward(parser, p, lm, dsq, Val(false))
            @test score ≈ score2 atol = 1.0e-3
            @test score == score3
            @test score2 == score4
            special = log_special(lm)
            expected = align_all(log_sum, p.logodds, special, dsq).score
            @test score ≈ expected atol = 1.0e-3
            @test align_all(log_sum, p.logodds, special, dsq; backward = true).score ≈ expected
            @test align_all(max, p.logodds, special, dsq).score <= expected
        end
    end
end

@testset "sums of logarithms" begin # logsum.c
    rng = HMMER.MersenneRNG(42)
    draw() = Float32((HMMER.rand_uniform(rng) - 0.5) * 40)
    errors = [abs(log(exp(Float64(a)) + exp(Float64(b))) - HMMER.fast_logsum(a, b)) / 20 for (a, b) in ((draw(), draw()) for _ in 1:1000)]
    @test maximum(errors) < 1.0e-4
    @test HMMER.fast_logsum(0.0f0, -Inf32) == HMMER.fast_logsum(-Inf32, 0.0f0) == 0
    @test HMMER.fast_logsum(-Inf32, -Inf32) == -Inf32
end

@testset "algorithms in log space" begin # generic_fwdback.c, generic_viterbi.c, generic_msv.c
    rng = HMMER.MersenneRNG(42)
    bg = Background(AMINO)
    for (M, L, n) in ((100, 200, 20), (1, 20, 3), (2, 20, 3), (20, 1, 3)), islocal in (true, false), multihit in (true, false)
        hmm = sample_hmm(rng, M, AMINO)
        lo = LogOdds(hmm, bg; islocal)
        xsc = HMMER.SpecialScores(L; islocal, multihit)
        nodes, matrix = HMMER.NodeScores(lo), HMMER.GenericMatrix(M, L)
        score(plus, nodes, xsc, dsq) = HMMER.generic_score(HMMER.fill_matrix!(plus, matrix, nodes, dsq, xsc), xsc)
        sequences = [random_residues(rng, AMINO, L) for _ in 1:n]
        viterbi = [score(HMMER.fast_max, nodes, xsc, dsq) for dsq in sequences]
        forward = [score(HMMER.fast_logsum, nodes, xsc, dsq) for dsq in sequences]
        @test all(viterbi .<= forward)
        # random sequences are not expected to match; true for most seeds, and this one is fixed
        M == 100 && islocal && multihit && @test sum(forward) < n * HMMER.null_score(HMMER.set_length!(Background(AMINO), L), L)
        if islocal
            special = (; xsc.loop, xsc.move, xsc.e_loop, xsc.e_move)
            @test viterbi ≈ [align_all(max, lo, special, dsq).score for dsq in sequences] atol = 1.0e-3
            exact = [align_all(log_sum, lo, special, dsq).score for dsq in sequences]
            @test maximum(abs, forward - exact) < 0.02 # sums come from a table
        end
        # MSV scores are Viterbi scores of a model without gaps
        ungapped = LogOdds(M, AMINO, fill(-Inf32, size(lo.tsc)), lo.msc)
        ungapped.tsc[T_MM + 1, 2:M] .= 0
        ungapped.tsc[T_BM + 1, 1:M] .= log(2 / (M * (M + 1)))
        local_multihit = HMMER.SpecialScores(L)
        for dsq in sequences
            @test HMMER.generic_msv_score(lo, dsq, 2.0f0) ≈ score(HMMER.fast_max, HMMER.NodeScores(ungapped), local_multihit, dsq) atol = 1.0e-3
        end
    end
end

@testset "sequences from the model" begin # generic_fwdback.c, utest_generation
    rng = HMMER.MersenneRNG(42)
    hmm, p = prepare(rng, 100, DNA)
    bg = Background(DNA)
    HMMER.set_length!(bg, 100)
    lm = LengthModel(100, false)
    special = log_special(lm)
    nats = map(1:20) do _
        dsq, tr = emit_profile(rng, hmm, p.logodds, lm)
        @test isvalid_path(tr, hmm.M, length(dsq))
        _, score = forward(p, lm, dsq)
        best = align_all(max, p.logodds, special, dsq).score
        @test path_score(tr, p.logodds, special, dsq) <= best + 1.0e-3
        @test best <= score + 1.0e-3
        score - HMMER.null_score(bg, length(dsq))
    end
    @test sum(nats) > 0
end

@testset "probability of all sequences" begin # generic_fwdback.c, utest_enumeration
    rng = HMMER.MersenneRNG(42)
    M = 6
    hmm, p = prepare(rng, M, DNA; enumerable = true)
    f = Background(DNA).f
    lm = LengthModel(0, false)
    total = 0.0
    for L in 1:M, x in Iterators.product(ntuple(_ -> 0x00:0x03, L)...)
        dsq = collect(UInt8, x)
        _, score = forward(p, lm, dsq)
        total += exp(score + sum(y -> log(f[y + 1]), dsq))
    end
    @test total ≈ 1 atol = 0.001
end

@testset "enumeration of all paths" begin # itest_brute.c
    hmm = ProfileHMM(3, DNA; name = "itest-brute")
    hmm.match .= 0.1
    hmm.match[1, :] .= 0.7
    hmm.match[:, 1] = [1, 0, 0, 0]
    hmm.insert .= 0.25
    set!(k, mm, mi, im, dd) = hmm.transitions[:, k + 1] = [mm, mi, 1 - mm - mi, im, 1 - im, 1 - dd, dd]
    set!(0, 0.8, 0.05, 0.9, 0.0)
    set!(1, 0.7, 0.2, 0.92, 0.57)
    set!(2, 0.1, 0.88, 0.94, 0.59)
    set!(3, 0.6, 0.4, 0.96, 0.0)
    hmm.transitions[MD, 4] = 0
    HMMER.set_consensus!(hmm)
    p = SearchProfile(hmm, Background(DNA))
    lo = p.logodds
    special = map(log, (; loop = 0.59, move = 0.41, e_loop = 0.57, e_move = 0.43))
    lm = LengthModel(0, true, 0.59f0, 0.41f0, 0.57f0, 0.43f0, 0, 0)

    # scores of all paths that emit `dsq`, from state `st` at node `k` after `i` residues
    function paths(st, k, i, s, dsq, found)
        L = length(dsq)
        t(a) = Float64(lo.tsc[a + 1, k + 1])
        emit(k) = i < L ? Float64(lo.msc[dsq[i + 1] + 1, k]) : -Inf
        go(st, k, i, ds) = s + ds == -Inf || paths(st, k, i, s + ds, dsq, found)
        if st in (:N, :J, :C)
            i < L && go(st, 0, i + 1, special.loop)
            st == :C ? i == L && push!(found, s + special.move) : go(:B, 0, i, special.move)
        elseif st == :B
            i < L && foreach(k -> go(:M, k, i + 1, lo.tsc[T_BM + 1, k] + emit(k)), 1:3)
        elseif st == :E
            go(:J, 0, i, special.e_loop)
            go(:C, 0, i, special.e_move)
        else
            to_M, to_D = st == :M ? (T_MM, T_MD) : st == :I ? (T_IM, nothing) : (T_DM, T_DD)
            if k < 3
                i < L && go(:M, k + 1, i + 1, t(to_M) + emit(k + 1))
                isnothing(to_D) || go(:D, k + 1, i, t(to_D))
                i < L && st != :D && go(:I, k, i + 1, t(st == :M ? T_MI : T_II))
            end
            st == :I || go(:E, 0, i, 0.0)
        end
        return found
    end
    for L in 1:4
        dsq = zeros(UInt8, L) # all A
        scores = paths(:N, 0, 0, 0.0, dsq, Float64[])
        total = log(sum(exp, scores))
        @test align_all(max, lo, special, dsq).score ≈ maximum(scores) atol = 1.0e-4
        @test align_all(log_sum, lo, special, dsq).score ≈ total atol = 1.0e-4
        fwd, score = forward(p, lm, dsq)
        @test score ≈ total atol = 1.0e-4
        @test last(backward(fwd, p, lm, dsq)) ≈ total atol = 1.0e-4
    end
end

@testset "posterior decoding" begin # decoding.c
    rng = HMMER.MersenneRNG(42)
    for abc in (AMINO, DNA), (M, L) in ((40, 40), (1, 40), (40, 1), (1, 1)), multihit in (true, false)
        hmm, p = prepare(rng, M, abc)
        lm = LengthModel(L, multihit)
        for _ in 1:10
            dsq = random_residues(rng, abc, L)
            pp = posteriors(p, lm, dsq)
            expected = decode(p.logodds, log_special(lm), dsq)
            @test main_states(pp, State_M, L) ≈ expected.m atol = 0.01 norm = x -> maximum(abs, x)
            @test main_states(pp, State_I, L) ≈ expected.i atol = 0.01 norm = x -> maximum(abs, x)
            for (s, name) in ((X_N, :n), (X_J, :j), (X_C, :c))
                @test [HMMER.special(pp, s, i) for i in 1:L] ≈ expected[name] atol = 0.01 norm = x -> maximum(abs, x)
            end
        end
    end
end

@testset "optimal accuracy alignment" begin # optacc.c
    rng = HMMER.MersenneRNG(42)
    for abc in (AMINO, DNA), (M, L) in ((45, 50), (1, 20), (45, 1)), multihit in (true, false)
        hmm, p = prepare(rng, M, abc)
        lm = LengthModel(L, multihit)
        for _ in 1:20
            dsq, emitted = emit_profile(rng, hmm, p.logodds, lm)
            pp = posteriors(p, lm, dsq)
            expected = decode(p.logodds, log_special(lm), dsq)
            ox = DPMatrix()
            accuracy, tr = HMMER.with_flush_to_zero() do
                accuracy = HMMER.optimal_accuracy!(ox, pp, p, lm)
                accuracy, HMMER.optimal_accuracy_trace!(Trace(), ox, pp, p, lm)
            end
            @test isvalid_path(tr, M, length(dsq))
            function expected_accuracy(tr)
                sum(1:length(tr)) do z
                    i, k, st = tr.i[z], tr.k[z], tr.st[z]
                    i == 0 && return 0.0
                    st == State.M ? expected.m[k, i] : st == State.I ? expected.i[k, i] :
                        st == State.N ? expected.n[i] : st == State.J ? expected.j[i] : expected.c[i]
                end
            end
            @test sum(tr.pp) ≈ expected_accuracy(tr) atol = 0.01 * max(1, length(dsq) / 20)
            # no path is better, and in particular not the one that emitted the sequence
            @test expected_accuracy(tr) >= expected_accuracy(emitted) - 0.01
        end
    end
end

@testset "null model from posteriors" begin # null2.c
    rng = HMMER.MersenneRNG(42)
    for abc in (AMINO, DNA)
        M, L = 72, 100
        hmm, p = prepare(rng, M, abc)
        lm = LengthModel(L)
        odds = exp.(Float64.(p.logodds.msc))
        for _ in 1:10
            dsq = random_residues(rng, abc, L)
            expected = decode(p.logodds, log_special(lm), dsq)
            outside = (sum(expected.i) + sum(expected.n) + sum(expected.j) + sum(expected.c)) / L
            null2 = zeros(Float32, abc.Kp)
            HMMER.with_flush_to_zero(() -> HMMER.null2_by_expectation!(null2, p, posteriors(p, lm, dsq)))
            canonical = [outside + sum(odds[x, k] * sum(view(expected.m, k, :)) / L for k in 1:M) for x in 1:(abc.K)]
            @test null2[1:(abc.K)] ≈ canonical atol = 0.01 norm = x -> maximum(abs, x)
            # degenerate residues have the average of those they stand for, and others are neutral
            for x in (abc.K + 1):(abc.Kp - 3)
                @test null2[x + 1] ≈ sum(canonical[abc.degen[:, x + 1]]) / abc.ndegen[x + 1] atol = 0.01
            end
            @test null2[[abc.K, abc.Kp - 2, abc.Kp - 1] .+ 1] == [1, 1, 1]
        end
    end
end

@testset "sampled alignments" begin # generic_stotrace.c and stotrace.c
    rng = HMMER.MersenneRNG(42)
    for (M, L) in ((6, 10), (30, 50))
        hmm, p = prepare(rng, M, AMINO)
        lm = LengthModel(L)
        special = log_special(lm)
        dsq = random_residues(rng, AMINO, L)
        fwd, _ = forward(p, lm, dsq)
        best = align_all(max, p.logodds, special, dsq).score
        tr = Trace()
        scores = map(1:5000) do _
            HMMER.with_flush_to_zero(() -> HMMER.stochastic_trace!(tr, rng, fwd, p, lm))
            isvalid_path(tr, M, L) || return Inf
            path_score(tr, p.logodds, special, dsq)
        end
        @test all(<=(best + 1.0e-3), scores)
        M == 6 && @test maximum(scores) ≈ best atol = 0.001 # all paths should have been sampled
    end
end

# --- Models ---------------------------------------------------------------------------

@testset "occupancy and composition" begin # p7_hmm.c
    rng = HMMER.MersenneRNG(42)
    for abc in (AMINO, DNA)
        occupancy, _ = HMMER.occupancy(sample_hmm(rng, 200, abc))
        @test sum(occupancy[2:end]) / 200 ≈ 0.6 atol = 0.1
        hmm = HMMER.set_composition!(sample_hmm(rng, 3, abc))
        counts = zeros(abc.K)
        for _ in 1:100_000, x in emit_core(rng, hmm)
            counts[x + 1] += 1
        end
        @test hmm.composition ≈ counts ./ sum(counts) atol = 0.03 norm = x -> maximum(abs, x)
    end
end

@testset "HMM files" begin # p7_hmmfile.c
    rng = HMMER.MersenneRNG(42)
    path = tempname()
    for abc in (AMINO, DNA, RNA), M in (1, 200)
        hmm = sample_hmm(rng, M, abc)
        hmm.checksum = 0xffeeddcc # with the highest bit set
        HMMER.write_hmm(path, hmm)
        again = HMMER.read_hmm(path)
        for field in (:M, :abc, :name, :consensus, :checksum)
            @test getfield(again, field) == getfield(hmm, field)
        end
        for field in (:match, :insert, :transitions)
            @test getfield(again, field) ≈ getfield(hmm, field) atol = 1.0e-4 norm = x -> maximum(abs, x)
        end
        # files of older versions, which have the same parameters
        text = read(path, String)
        for version in ("3/e [3.0 | March 2010]", "3/d [3.0b3 | November 2009]")
            write(path, replace(text, r"^HMMER3/f.*$"m => "HMMER$version"))
            @test HMMER.read_hmm(path).match == again.match
        end
        # the binary format keeps all the digits
        open(io -> HMMER.write_binary_hmm(io, hmm), path, "w")
        again = HMMER.read_hmm(path)
        for field in (:M, :abc, :name, :consensus, :checksum, :match, :insert, :transitions)
            @test getfield(again, field) == getfield(hmm, field)
        end
    end
end

# an alignment given as text, in digital form
digital(rows, abc = AMINO) = HMMER.digitize!(MSA(rows, ["seq$i" for i in eachindex(rows)]; name = "test"), abc)

@testset "model construction" begin # build.c
    msa = digital(
        [
            "--ACDEFGHIKLMNPZXS-TVW-Yyy", "aaACDEFGHIKLMNPQRS-TVWw---",
            "aaAC-EFGHIKLMNPQRS-TVW-Y--", "aaAC-EFGHIKLMNPQRS-TVW-Y--",
        ]
    )
    @test HMMER.build(msa).M == 21

    # Missing data before and after each kind of state. These traces do not need any change,
    # so that they give back the same alignment.
    consensus = collect("xxxxx.xxxxxxxxxxxx.xxx") .== 'x'
    rows = [
        "~~~~~~GHIKLMNPQRST~~~~", "~~~~~aGHIKLMNPQRSTa~~~", "~~~~~~-HIKLMNPQRS-~~~~",
        "ACDEF.GHIKLMNPQRST.VWY", "ACDEF.GHIKLMNPQRST.VWY",
    ]
    msa = digital(rows)
    traces = [HMMER.trace_from_alignment(row, consensus, AMINO) for row in msa.rows]
    again = HMMER.align_traces(msa.rows, msa.names, traces, count(consensus), AMINO)
    @test String.(copy.(again.rows)) == rows
end

@testset "traces from alignments" begin # p7_trace.c
    consensus = Bool[0, 1, 1, 1, 1, 0]
    rows = ["AAAAAA", "-AAA--", "AA--AA"]
    msa = digital(rows)
    traces = [HMMER.trace_from_alignment(row, consensus, AMINO) for row in msa.rows]
    (; B, E, M, I, D) = (; State.B, State.E, State.M, State.I, State.D)
    @test [tr.st for tr in traces] == [[B, I, M, M, M, M, I, E], [B, M, M, M, D, E], [B, I, M, D, D, M, I, E]]
    @test [tr.k for tr in traces] == [[0, 0, 1, 2, 3, 4, 4, 0], [0, 1, 2, 3, 4, 0], [0, 0, 1, 2, 3, 4, 4, 0]]
    @test [tr.i for tr in traces] == [[0, 1, 2, 3, 4, 5, 6, 0], [0, 2, 3, 4, 0, 0], [0, 1, 2, 0, 0, 5, 6, 0]]
    again = HMMER.align_traces(msa.rows, msa.names, traces, 4, AMINO)
    @test [replace(uppercase(String(copy(row))), '.' => '-') for row in again.rows] == rows
    @test String(copy(again.rf)) == ".xxxx."
end

# --- Easel ----------------------------------------------------------------------------

@testset "position-based weights" begin # esl_msaweight.c
    weights(rows, abc) = HMMER.position_based_weights!(digital(rows, abc)).weights
    for (rows, expected, alphabets) in (
                (fill("AAAAA", 5), ones(5), (AMINO, DNA)),
                (["AAAAA", "AAAAA", "CCCCC", "CCCCC", "TTTTT"], [0.833333, 0.833333, 0.833333, 0.833333, 1.66667], (AMINO, DNA)),
                (["GYVGS", "GFDGF", "GYDGF", "GYQGG"], [1.066667, 1.066667, 0.8, 1.066667], (AMINO,)),
                (["AAAAAAAAAA", "TTAAAAAAAA", "ATAAAACCCC", "GGGAAGGGGG"], [0.8, 0.8, 1.0, 1.4], (AMINO, DNA)),
                (["A----", "-C---", "--G--", "---T-", "----T"], ones(5), (AMINO, DNA)),
            ), abc in alphabets
        @test weights(rows, abc) ≈ expected atol = 1.0e-4
    end
end

@testset "tree and cluster weights" begin # esl_msaweight.c
    tree(rows, abc) = HMMER.tree_weights!(digital(rows, abc)).weights
    clusters(rows, abc, maxid) = HMMER.cluster_weights!(digital(rows, abc), maxid).weights
    contrived = [0.833333, 0.833333, 0.833333, 0.833333, 1.66667]
    for (rows, by_tree, by_cluster, alphabets) in (
                (fill("AAAAA", 5), ones(5), ones(5), (AMINO, DNA)),
                (["AAAAA", "AAAAA", "CCCCC", "CCCCC", "TTTTT"], contrived, contrived, (AMINO, DNA)),
                (["GYVGS", "GFDGF", "GYDGF", "GYQGG"], [1.125, 0.875, 0.875, 1.125], [1.333333, 0.666667, 0.666667, 1.333333], (AMINO,)),
                (
                    ["AAAAAAAAAA", "TTAAAAAAAA", "ATAAAACCCC", "GGGAAGGGGG"], [0.76087, 0.76087, 1.086957, 1.391304],
                    [0.666667, 0.666667, 1.333333, 1.333333], (AMINO, DNA),
                ),
                (["A----", "-C---", "--G--", "---T-", "----T"], ones(5), ones(5), (AMINO, DNA)),
            ), abc in alphabets
        @test tree(rows, abc) ≈ by_tree atol = 1.0e-4
        @test clusters(rows, abc, 0.62) ≈ by_cluster atol = 1.0e-4
        @test clusters(rows, abc, 0.0) == ones(length(rows))
    end
end

@testset "single linkage clusters" begin # esl_msacluster.c
    msa = digital(
        [
            "AAAAAAAAAA", "AAAAAAAAAA", "AAAAAAAAAC", "AAAAAAAADD", "AAAAAAAEEE", "AAAAAAFFFF",
            "AAAAAGGGGG", "AAAAHHHHHH", "AAAIIIIIII", "AAKKKKKKKK", "ALLLLLLLLL", "MMMMMMMMMM",
        ]
    )
    for (maxid, n) in ((1.0, 11), (0.5, 6), (0.0, 1))
        clusters, found = HMMER.single_linkage(msa, maxid)
        @test found == n == clusters[end]
    end
end

@testset "fragments" begin # esl_msa.c, utest_MarkFragments; build.c uses another rule
    rows = ["A"^20, "."^9 * "A"^11, "."^10 * "A"^10, "."^11 * "A"^9]
    fragments(threshold) = [HMMER.missingcode(RNA) in row for row in HMMER.mark_fragments!(digital(rows, RNA), threshold).rows]
    @test fragments(0.5) == [false, false, true, true]
    @test fragments(0.0) == [false, false, false, false]
    @test fragments(0.99) == [false, true, true, true]
end

@testset "counts of degenerate residues" begin # esl_alphabet.c
    counts = zeros(Float32, 21)
    foreach(x -> HMMER.count_residue!(counts, AMINO, x, 1.0f0), HMMER.digitize(AMINO, "X~-Z.UAX"))
    expected = Dict('A' => 1.1, 'C' => 1.1, 'E' => 0.6, 'Q' => 0.6, '-' => 2.0)
    @test counts ≈ [get(expected, c, 0.1) for c in "ACDEFGHIKLMNPQRSTVWY-"] atol = 1.0e-4
end

@testset "fit of a Gumbel distribution" begin # esl_gumbel.c
    rng = HMMER.MersenneRNG(42)
    x = [HMMER.gumbel_invcdf(1 - HMMER.rand_uniform(rng), -20.0, 0.4) for _ in 1:10_000]
    mu, lambda = HMMER.gumbel_fit(x)
    @test mu ≈ -20 rtol = 0.01
    @test lambda ≈ 0.4 rtol = 0.03
    @test HMMER.gumbel_fit_mu(x, 0.4) ≈ -20 rtol = 0.01
end

@testset "seqmodel: normalization" begin
    isnormalized(p) = all(≈(1; atol = 1.0e-4), sum(p; dims = 1))
    for abc in (AMINO, DNA), (name, scores) in HMMER.SCORE_MATRICES
        size(scores, 1) == abc.K || continue
        residues = filter(x -> HMMER.isresidue(abc, x), UInt8(0):UInt8(abc.Kp - 1))
        hmm = HMMER.sequence_model(HMMER.Sequence("test", residues, abc), HMMER.ScoreSystem(abc; popen = 0.1, mx = name))
        @test isnormalized(hmm.match)
        @test isnormalized(hmm.insert)
        @test all(rows -> isnormalized(hmm.transitions[rows, :]), (1:3, 4:5, 6:7))
    end
end

@testset "data for searches of DNA" begin # p7_scoredata.c, which does not check the values
    hmm = sample_hmm(HMMER.MersenneRNG(42), 100, DNA)
    hmm.evparam, hmm.max_length = (-8.0f0, 0.7f0, -9.0f0, 0.7f0, -4.0f0, 0.7f0), 300
    model = HMMER.LongTargetProfile(hmm, Background(DNA))
    # shares of the length before and after each node
    @test issorted(model.prefix[2:100]) && issorted(model.suffix[3:101]; rev = true)
    @test model.prefix[100] ≈ 1 && model.suffix[3] ≤ 1.0001
    @test all(>=(0), model.prefix) && all(>=(0), model.suffix)
    @test model.emissions ≈ hmm.match[:, 2:101] rtol = 1.0e-5
end
