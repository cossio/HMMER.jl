# State paths ("traces") of a sequence through a model.

"The states of a path: `State.M`, `State.D`, ..."
module State
    @enum Kind::UInt8 M D I S N B E C T J X
end

"""
A state path. Step `z` is in state `st[z]`, at model node `k[z]` (0 outside the model),
emitting residue `i[z]` (0 if none) with posterior probability `pp[z]`.
"""
struct Trace
    st::Vector{State.Kind}
    k::Vector{Int32}
    i::Vector{Int32}
    pp::Vector{Float32}
end
Trace() = Trace(State.Kind[], Int32[], Int32[], Float32[])
Base.length(tr::Trace) = length(tr.st)
Base.sizehint!(tr::Trace, n::Integer) = (foreach(v -> sizehint!(v, n), (tr.st, tr.k, tr.i, tr.pp)); tr)
Base.empty!(tr::Trace) = (foreach(empty!, (tr.st, tr.k, tr.i, tr.pp)); tr)

function append_state!(tr::Trace, st::State.Kind, k::Integer, i::Integer, pp::Float32 = 0.0f0)
    if st == State.N || st == State.C || st == State.J # these emit on transition
        k = 0
        (isempty(tr.st) || tr.st[end] != st) && (i = 0; pp = 0.0f0)
    elseif st == State.D
        i = 0
        pp = 0.0f0
    elseif st != State.M && st != State.I
        k = i = 0
        pp = 0.0f0
    end
    push!(tr.st, st)
    push!(tr.k, k)
    push!(tr.i, i)
    push!(tr.pp, pp)
    return tr
end

"Turn a trace that was collected from end to start around."
function reverse_trace!(tr::Trace)
    st, i, pp = tr.st, tr.i, tr.pp
    # N, C and J emit on transition, so their residues move to the other end of each run
    for z in 1:(length(tr) - 1)
        if st[z] == st[z + 1] && st[z] in (State.N, State.C, State.J) && i[z] == 0 && i[z + 1] > 0
            i[z], i[z + 1] = i[z + 1], 0
            pp[z], pp[z + 1] = pp[z + 1], 0.0f0
        end
    end
    foreach(reverse!, (st, tr.k, i, pp))
    return tr
end

"""
Trace of an aligned sequence, given which alignment columns are consensus columns. Residues
are numbered by alignment column. With `repair`, D→I and I→D transitions, which the model lacks,
are replaced by match states.
"""
function trace_from_alignment(row::Vector{UInt8}, isconsensus::AbstractVector{Bool}, abc::Alphabet; repair::Bool = true)
    tr = sizehint!(Trace(), length(row) + 2)
    append_state!(tr, State.B, 0, 0)
    k = 0
    for (col, x) in enumerate(row)
        consensus = isconsensus[col]
        k += consensus
        if ismissingdata(abc, x)
            tr.st[end] == State.X || append_state!(tr, State.X, 0, 0)
        elseif isgap(abc, x)
            consensus && append_state!(tr, State.D, k, 0)
        else
            append_state!(tr, consensus ? State.M : State.I, k, col)
        end
    end
    append_state!(tr, State.E, 0, 0)
    return repair ? repair_trace!(tr) : tr
end

function repair_trace!(tr::Trace)
    n = length(tr)
    from, to = 1, 1
    while from <= n
        st = tr.st[from]
        next = from < n ? tr.st[from + 1] : nothing
        k, i = tr.k[from], tr.i[from]
        if st == State.D && next == State.I
            st = State.M
            i = tr.i[from + 1]
            from += 1
        elseif st == State.I && next == State.D
            st = State.M
            k = tr.k[from + 1]
            from += 1
        end
        tr.st[to], tr.k[to], tr.i[to] = st, k, i
        from += 1
        to += 1
    end
    foreach(Base.Fix2(resize!, to - 1), (tr.st, tr.k, tr.i, tr.pp))
    return tr
end

"Add the emissions and transitions used by `tr` to the counts in `hmm`, with weight `wt`."
function count_trace!(hmm::ProfileHMM, row::Vector{UInt8}, wt::Float32, tr::Trace)
    st = tr.st
    t = hmm.transitions
    n = length(tr)
    first, last = 1, n
    # In fragments, count only from the first to the last match state. As in C HMMER, the
    # emission of the last one is left out.
    if st[1] == State.B && st[2] == State.X
        z = findnext(==(State.M), st, 3)
        !isnothing(z) && z < n && (first = z)
    end
    if st[n] == State.E && st[n - 1] == State.X
        z = findprev(==(State.M), st, n - 2)
        !isnothing(z) && z > 1 && (last = z)
    end
    for z in first:(last - 1)
        s, s2 = st[z], st[z + 1]
        s == State.X && continue
        k, k2 = tr.k[z], tr.k[z + 1]
        if s == State.M
            count_residue!(view(hmm.match, :, k + 1), hmm.abc, row[tr.i[z]], wt)
        elseif s == State.I
            count_residue!(view(hmm.insert, :, k + 1), hmm.abc, row[tr.i[z]], wt)
        end
        s2 == State.X && continue
        if s == State.B
            if s2 == State.M && k2 > 1 # local entry: count as passing through deletes
                t[MD, 1] += wt
                for kk in 1:(k2 - 2)
                    t[DD, kk + 1] += wt
                end
                t[DM, k2] += wt
            else
                t[s2 == State.M ? MM : s2 == State.I ? MI : MD, 1] += wt
            end
        elseif s == State.M
            t[s2 == State.I ? MI : s2 == State.D ? MD : MM, k + 1] += wt
        elseif s == State.I
            t[s2 == State.I ? II : IM, k + 1] += wt
        elseif s == State.D
            t[s2 == State.D ? DD : DM, k + 1] += wt
        end
    end
    return hmm
end
