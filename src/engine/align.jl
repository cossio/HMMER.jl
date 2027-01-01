# Aligning sequences to a profile.

"""
    align(hmm, sequences; mapali=nothing, trim=false, threads=Threads.nthreads()) -> MSA

Align sequences to a profile HMM, as `hmmalign` does. `sequences` is a vector of
[`Sequence`](@ref)s, the path of a file, or an `IO`.

In the resulting [`MSA`](@ref), the columns of the model have residues in upper case and
deletions as `-`, and are marked `x` in `rf`; insertions are in lower case, padded with `.`.
The field `pp` has the confidence in each aligned residue.

With `mapali`, the alignment that the model was built from, as an [`MSA`](@ref) or an input to read
it from, the result has its sequences first. With `trim`, residues that are not aligned at either
end of the sequences are left out.
"""
align(hmm::ProfileHMM, path::Input; format=nothing, kws...) =
    align(hmm, read_sequences(path; format, abc=hmm.abc); kws...)

function align(hmm::ProfileHMM, sequences; mapali=nothing, trim::Bool=false, threads::Integer=Threads.nthreads())
    abc = hmm.abc
    seqs = Sequence[digitized(sq, abc) for sq in sequences]
    isempty(seqs) && fail("no sequences to align")
    p = SearchProfile(hmm, Background(abc))
    traces = Vector{Trace}(undef, length(seqs))
    parallel_foreach(Workspace, length(seqs), threads) do ws, i
        traces[i] = align_sequence(ws, p, seqs[i].residues)
    end
    nmapped = 0
    if !isnothing(mapali)
        mapped, mapped_traces = map_alignment(hmm, mapali)
        nmapped = length(mapped)
        seqs, traces = [mapped; seqs], [mapped_traces; traces]
    end
    msa = align_traces([sq.residues for sq in seqs], [sq.name for sq in seqs], traces, hmm.M, abc;
        all_consensus=true, trim, pp_from=nmapped + 1)
    annotate_sequences!(msa, seqs)
    return annotate_mask!(msa, hmm)
end

"Copy the mask of a model to an alignment that has all its match columns."
function annotate_mask!(msa::MSA, hmm::ProfileHMM)
    isnothing(hmm.mm) && return msa
    msa.mm = fill(UInt8('.'), msa.alen)
    # as in C HMMER, the last node is left out
    for (k, col) in enumerate(findall(==(UInt8('x')), msa.rf)[1:(end - 1)])
        msa.mm[col] = hmm.mm[k]
    end
    return msa
end

"Copy the accessions and descriptions of sequences to an alignment of them."
function annotate_sequences!(msa::MSA, seqs)
    optional(s) = isempty(s) ? nothing : s
    any(sq -> !isempty(sq.acc), seqs) && (msa.sqacc = Union{String,Nothing}[optional(sq.acc) for sq in seqs])
    any(sq -> !isempty(sq.desc), seqs) && (msa.sqdesc = Union{String,Nothing}[optional(sq.desc) for sq in seqs])
    return msa
end

"""
The sequences of the alignment that `hmm` was built from, still with gaps, and their traces. The
coordinates of the traces are columns of the alignment.
"""
map_alignment(hmm::ProfileHMM, mapali::Input) = map_alignment(hmm, read_msa(mapali; abc=hmm.abc))
function map_alignment(hmm::ProfileHMM, msa::MSA)
    msa.abc === hmm.abc || (msa = digitize!(copy_for_editing(msa), hmm.abc))
    isnothing(hmm.checksum) && fail("the HMM has no checksum, which is needed to map an alignment to it")
    isnothing(hmm.map) && fail("the HMM has no map to the columns of an alignment")
    hmm.checksum == checksum(msa) ||
        fail("the alignment to map isn't the one that the HMM was built from (checksum mismatch)")
    ismatch = falses(msa.alen)
    ismatch[hmm.map] .= true
    annotation(a, i) = isnothing(a) ? "" : something(a[i], "")
    seqs = [
        Sequence(msa.names[i], row, msa.abc; acc=annotation(msa.sqacc, i), desc=annotation(msa.sqdesc, i))
        for (i, row) in enumerate(msa.rows)
    ]
    return seqs, [trace_from_alignment(row, ismatch, msa.abc; repair=false) for row in msa.rows]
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
some calls fail, throws the exception of the first one. `finish` is called with each `state`.
"""
function parallel_foreach(f, state, n::Int, threads::Integer; finish=identity)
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
        finish(s)
    end
    if min(threads, n) <= 1
        worker()
    else
        foreach(wait, [Threads.@spawn(worker()) for _ in 1:min(threads, n)])
    end
    failure[] <= n && throw(exceptions[failure[]])
    return nothing
end
