# Random models and sequences, for the tests of HMMER's suite that use them. A fixed stream of
# random numbers, which does not depend on the Julia version, makes the tests reproducible.
# Ported from `p7_hmm_Sample*`, `p7_CoreEmit` and `p7_ProfileEmit`.

module HMMERSampling

using HMMER: HMMER, Alphabet, Background, LogOdds, ProfileHMM, Sequence, State, Trace, append_state!,
    rand_uniform, rand_roll, random_sequence!, textize, MM, MI, MD, IM, II, DM, DD, T_BM

"Uniform sample of `n` probabilities."
function probabilities(rng, n)
    p = [-log(1 - rand_uniform(rng)) for _ in 1:n]
    return Float32.(p ./ sum(p))
end

"Index sampled in proportion to `p`."
function choose(rng, p)
    roll = rand_uniform(rng) * sum(Float64, p)
    for (i, x) in enumerate(p)
        roll -= x
        roll < 0 && return i
    end
    return findlast(>(0), p)
end

"A model with random parameters; if `enumerable`, one without insertions."
function sample_hmm(rng, M, abc::Alphabet; enumerable = false)
    hmm = ProfileHMM(M, abc; name = "sampled-hmm")
    t = hmm.transitions
    hmm.match[1, 1] = 1
    for k in 0:M
        k > 0 && (hmm.match[:, k + 1] = probabilities(rng, abc.K))
        hmm.insert[:, k + 1] = probabilities(rng, abc.K)
        if enumerable
            t[[MM, MD], k + 1] = probabilities(rng, 2)
            t[IM, k + 1] = 1
        else
            t[[MM, MI, MD], k + 1] = probabilities(rng, 3)
            t[[IM, II], k + 1] = probabilities(rng, 2)
        end
        t[[DM, DD], k + 1] = k > 0 ? probabilities(rng, 2) : [1, 0]
    end
    # no transitions to D from the last node, and those to M are to E
    t[[MM, MI], M + 1] = enumerable ? [1, 0] : probabilities(rng, 2)
    t[MD, M + 1] = 0
    t[[DM, DD], M + 1] = [1, 0]
    return HMMER.set_consensus!(hmm)
end

"Digital sequence of independent residues."
random_residues(rng, abc::Alphabet, L) = random_sequence!(Vector{UInt8}(undef, L), rng, Background(abc).f)

"Residues emitted by the core model."
function emit_core(rng, hmm::ProfileHMM)
    dsq = UInt8[]
    t = hmm.transitions
    st, k = State.M, 0
    while true
        rows, next = st == State.M ? ((MM, MI, MD), (State.M, State.I, State.D)) :
            st == State.I ? ((IM, II), (State.M, State.I)) : ((DM, DD), (State.M, State.D))
        st = next[choose(rng, [t[r, k + 1] for r in rows])]
        k += st != State.I
        k > hmm.M && return dsq
        st == State.M && push!(dsq, choose(rng, view(hmm.match, :, k + 1)) - 1)
        st == State.I && push!(dsq, choose(rng, view(hmm.insert, :, k + 1)) - 1)
    end
    return
end

"""
Residues emitted by the local profile, configured by `lm`, and the state path. Insertions
have the background composition if `iid_insertions`, as the scores of a profile assume.
"""
function emit_profile(rng, hmm::ProfileHMM, lo::LogOdds, lm; iid_insertions = false)
    f = Background(hmm.abc).f
    M, t = hmm.M, hmm.transitions
    dsq = UInt8[]
    tr = Trace()
    add(st, k = 0) = append_state!(tr, st, k, length(dsq))
    emit(p) = push!(dsq, choose(rng, p) - 1)
    foreach(add, (State.S, State.N))
    flank = State.N
    while true
        while rand_uniform(rng) >= lm.move
            emit(f)
            add(flank)
        end
        flank == State.C && (add(State.T); break)
        add(State.B)
        k = choose(rng, [exp(lo.tsc[T_BM + 1, k]) * (M - k + 1) for k in 1:M])
        last = k + rand_roll(rng, M - k + 1)
        st = State.M
        while true
            st == State.M && emit(view(hmm.match, :, k + 1))
            st == State.I && emit(iid_insertions ? f : view(hmm.insert, :, k + 1))
            add(st, k)
            st != State.I && k == last && break
            rows, next = st == State.M ? ((MM, MI, MD), (State.M, State.I, State.D)) :
                st == State.I ? ((IM, II), (State.M, State.I)) : ((DM, DD), (State.M, State.D))
            st = next[choose(rng, [t[r, k + 1] for r in rows])]
            k += st != State.I
        end
        add(State.E)
        flank = rand_uniform(rng) < lm.e_move ? State.C : State.J
        add(flank)
    end
    return dsq, tr
end

text_sequence(name, abc, dsq) = Sequence(name, String(textize(abc, dsq)))

end # module
