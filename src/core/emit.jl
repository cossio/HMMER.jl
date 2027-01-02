# Sequences sampled from a model, and its consensus.

"Index from 1 to `length(p)`, sampled with probability proportional to `p`."
function choose(rng::AnyRNG, p::AbstractVector{Float32})
    roll = rand_uniform(rng)
    norm = 0.0
    for x in p
        norm += x
    end
    total = 0.0
    @inbounds for i in eachindex(p)
        total += p[i]
        roll < total / norm && return i
    end
    return fail("can't sample from probabilities that add up to ", norm)
end

"The state after `st` at node `k`."
function next_state(rng::AnyRNG, hmm::ProfileHMM, st::UInt8, k::Int)
    t = view(hmm.transitions, :, k + 1)
    st == State.I && return choose(rng, view(t, IM:II)) == 1 ? State.M : State.I
    st == State.D && return choose(rng, view(t, DM:DD)) == 1 ? State.M : State.D
    x = choose(rng, view(t, MM:MD))
    return x == 1 ? State.M : x == 2 ? State.I : State.D
end

"Sample a path through the whole model. Returns the residues, and adds the path to `tr`, if given."
function emit_core(rng::AnyRNG, hmm::ProfileHMM, tr::Union{Trace, Nothing} = nothing)
    dsq = sizehint!(UInt8[], hmm.M)
    isnothing(tr) || append_state!(tr, State.B, 0, 0)
    st, k = State.B, 0
    while true
        st = next_state(rng, hmm, st, k)
        k += st != State.I
        k > hmm.M && break
        st == State.M && push!(dsq, choose(rng, view(hmm.match, :, k + 1)) - 1)
        st == State.I && push!(dsq, choose(rng, view(hmm.insert, :, k + 1)) - 1)
        isnothing(tr) || append_state!(tr, st, k, length(dsq))
    end
    isnothing(tr) || append_state!(tr, State.E, 0, 0)
    return dsq
end

"How a search profile is aligned to sequences."
function profile_mode(mode::Symbol)
    check_choice(mode, :mode, (:local, :unilocal, :glocal, :uniglocal))
    return (islocal = mode in (:local, :unilocal), multihit = mode in (:local, :glocal))
end

"""
Return a function of `rng` that samples a path through the search profile of `hmm`, configured for
sequences of length `L`, and returns the residues.
"""
function profile_emitter(hmm::ProfileHMM, mode::Symbol, L::Integer)
    (; islocal, multihit) = profile_mode(mode)
    M = hmm.M
    bg = Background(hmm.abc)
    # as in C HMMER, probabilities go through logarithms in single precision
    unlog(p::Float32) = Float32(exp(Float64(Float32(log(Float64(p))))))
    nj = multihit ? 1.0f0 : 0.0f0
    move = (2.0f0 + nj) / (Float32(L) + 2.0f0 + nj)
    flank = [unlog(1.0f0 - move), unlog(move)]
    tsc = LogOdds(hmm, bg).tsc
    entry = Float32[exp(Float64(tsc[T_BM + 1, k])) * (M - k + 1) for k in 1:M]
    return function (rng::AnyRNG)
        dsq = UInt8[]
        emit(p) = push!(dsq, choose(rng, p) - 1)
        pass_flank() = while choose(rng, flank) == 1
            emit(bg.f)
        end
        while true
            pass_flank()
            st, k, last = State.B, 0, M
            if islocal
                k = choose(rng, entry)
                last = k + rand_roll(rng, M - k + 1)
                st = State.M
                emit(view(hmm.match, :, k + 1))
            end
            while st == State.I || k < last
                st = next_state(rng, hmm, st, k)
                # as in C HMMER, paths that start by a deletion skip the second node too
                k += st == State.I ? 0 : st == State.D && k == 0 ? min(2, M) : 1
                st == State.M && emit(view(hmm.match, :, k + 1))
                st == State.I && emit(view(hmm.insert, :, k + 1))
            end
            # draws a number even if only one hit is possible
            choose(rng, multihit ? Float32[0.5, 0.5] : Float32[0, 1]) == 2 && break
        end
        pass_flank()
        return dsq
    end
end

sample_name(hmm::ProfileHMM, i::Integer) = string(hmm.name, "-sample", i)

"""
    emit(hmm, n=1; profile=false, mode=:local, L=400, seed=0) -> Vector{Sequence}

Sample `n` sequences from a profile HMM, as `hmmemit` does.

By default, each is a path through the whole model. With `profile=true`, they are sampled from the
profile used in searches, which adds unaligned residues: `mode` is `:local`, `:unilocal`, `:glocal`
or `:uniglocal`, and `L` is the length of sequence for which the profile is configured.

`seed` makes the result reproducible; 0 picks an arbitrary one.

    emit(rng, hmm, n=1; kws...)

Take the random numbers from `rng`, such as a `Random.Xoshiro`.
"""
emit(hmm::ProfileHMM, n::Integer = 1; seed::Integer = 0, kws...) = emit(KnuthRNG(seed), hmm, n; kws...)
emit(rng::AnyRNG, hmm::ProfileHMM, n::Integer = 1; kws...) = collect(Sequence, emitted(rng, hmm, n; kws...))

"The sequences of [`emit`](@ref), sampled one by one."
function emitted(rng::AnyRNG, hmm::ProfileHMM, n::Integer; profile::Bool = false, mode::Symbol = :local, L::Integer = 400)
    sample = profile ? profile_emitter(hmm, mode, L) : rng -> emit_core(rng, hmm)
    return (Sequence(sample_name(hmm, i), sample(rng), hmm.abc) for i in 1:n)
end

"""
    emit_alignment(hmm, n; seed=0) -> MSA
    emit_alignment(rng, hmm, n) -> MSA

Sample `n` sequences from a profile HMM, aligned to it. The arguments are those of [`emit`](@ref).
"""
emit_alignment(hmm::ProfileHMM, n::Integer; seed::Integer = 0) = emit_alignment(KnuthRNG(seed), hmm, n)
function emit_alignment(rng::AnyRNG, hmm::ProfileHMM, n::Integer)
    traces = [sizehint!(Trace(), hmm.M + 2) for _ in 1:n]
    sequences = [emit_core(rng, hmm, tr) for tr in traces]
    names = [sample_name(hmm, i) for i in 1:n]
    msa = align_traces(sequences, names, traces, hmm.M, hmm.abc; all_consensus = true)
    return annotate_mask!(msa, hmm)
end

"""
    consensus(hmm; minl=0.0, minu=0.0) -> Sequence

The most probable residue of each match state of a profile HMM. They are in upper case if their
probability is at least `minu`, and in lower case otherwise; those with a probability below `minl`
and masked positions are `x` for proteins, `n` for nucleic acids.
"""
function consensus(hmm::ProfileHMM; minl::Real = 0.0, minu::Real = 0.0)
    unknown = lowerbyte(symbol(hmm.abc, unknowncode(hmm.abc)))
    residues = map(1:hmm.M) do k
        p, x = findmax(view(hmm.match, :, k + 1))
        masked = ismasked(hmm, k)
        (masked || p < Float32(minl)) && return unknown
        c = symbol(hmm.abc, x - 1)
        return p >= Float32(minu) ? upperbyte(c) : lowerbyte(c)
    end
    return Sequence(hmm.name * "-consensus", residues)
end
