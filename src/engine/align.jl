# Aligning sequences to a profile.

"""
    align(hmm, sequences; threads=Threads.nthreads()) -> MSA

Align sequences to a profile HMM, as `hmmalign` does. `sequences` is a vector of
[`Sequence`](@ref)s or the path of a file.

In the resulting [`MSA`](@ref), the columns of the model have residues in upper case and
deletions as `-`, and are marked `x` in `rf`; insertions are in lower case, padded with `.`.
The field `pp` has the confidence in each aligned residue.
"""
align(hmm::ProfileHMM, path::AbstractString; format=nothing, kws...) =
    align(hmm, read_sequences(path; format, abc=hmm.abc); kws...)

function align(hmm::ProfileHMM, sequences; threads::Integer=Threads.nthreads())
    abc = hmm.abc
    seqs = Sequence[isnothing(sq.abc) ? digitized(sq, abc) : sq for sq in sequences]
    isempty(seqs) && fail("no sequences to align")
    all(sq -> sq.abc === abc, seqs) || fail("the sequences and the model have different alphabets")
    p = SearchProfile(hmm, Background(abc))
    traces = Vector{Trace}(undef, length(seqs))
    parallel_foreach(Workspace, length(seqs), threads) do ws, i
        traces[i] = align_sequence(ws, p, seqs[i].residues)
    end
    msa = align_traces([sq.residues for sq in seqs], [sq.name for sq in seqs], traces, hmm.M, abc; all_consensus=true, haspp=true)
    optional(s) = isempty(s) ? nothing : s
    any(sq -> !isempty(sq.acc), seqs) && (msa.sqacc = Union{String,Nothing}[optional(sq.acc) for sq in seqs])
    any(sq -> !isempty(sq.desc), seqs) && (msa.sqdesc = Union{String,Nothing}[optional(sq.desc) for sq in seqs])
    if !isnothing(hmm.mm)
        msa.mm = fill(UInt8('.'), msa.alen)
        # as in C HMMER, the last node is left out
        for (k, col) in enumerate(findall(==(UInt8('x')), msa.rf)[1:(end - 1)])
            msa.mm[col] = hmm.mm[k]
        end
    end
    return msa
end

"Optimal accuracy alignment of a sequence to one pass through the model."
function align_sequence(ws::Workspace, p::SearchProfile, dsq::Vector{UInt8})
    L = length(dsq)
    L == 0 && return Trace()
    lm = LengthModel(L, false)
    GC.@preserve dsq begin
        forward!(ws.fwd, p, lm, pointer(dsq), L, Val(true))
        backward!(ws.bck, ws.fwd, p, lm, pointer(dsq), L, Val(true))
    end
    decode!(ws.bck, ws.fwd, ws.bck, lm) || return generic_trace(p, dsq)
    optimal_accuracy!(ws.fwd, ws.bck, p, lm)
    return optimal_accuracy_trace!(Trace(), ws.fwd, ws.bck, p, lm)
end

"""
Call `f(state, i)` for `i` from 1 to `n` on several threads, each with its own `state`. If
some calls fail, throws the exception of the first one.
"""
function parallel_foreach(f, state, n::Int, threads::Integer)
    next = Threads.Atomic{Int}(1)
    failure = Threads.Atomic{Int}(n + 1)
    exceptions = Dict{Int,Any}()
    guard = ReentrantLock()
    function worker()
        s = state()
        while (i = Threads.atomic_add!(next, 1)) <= n && i < failure[]
            try
                f(s, i)
            catch e
                Threads.atomic_min!(failure, i)
                @lock guard exceptions[i] = e
            end
        end
    end
    if min(threads, n) <= 1
        worker()
    else
        foreach(wait, [Threads.@spawn(worker()) for _ in 1:min(threads, n)])
    end
    failure[] <= n && throw(exceptions[failure[]])
    return nothing
end
