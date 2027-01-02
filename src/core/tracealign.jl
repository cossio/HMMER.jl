# Multiple alignments from a set of traces to a common model.

encode_pp(p::Float32) = p + 0.05 >= 1.0 ? UInt8('*') : UInt8('0') + trunc(UInt8, (p + 0.05) * 10.0)

"""
Align `sequences` (digital; `tr.i` indexes into them) by their `traces` to a model of `M`
match states. The result is in text mode, with insertions in lower case. With `all_consensus`,
match columns that no sequence uses are kept; with `trim`, residues before the first match column
and after the last one are left out. Posterior probabilities are annotated for the sequences
from `pp_from` on.
"""
function align_traces(
        sequences::AbstractVector{Vector{UInt8}}, names, traces::Vector{Trace}, M::Int, abc::Alphabet;
        all_consensus::Bool = false, trim::Bool = false, pp_from::Int = typemax(Int)
    )
    haspp = pp_from <= length(traces)
    # width of the insertion after each match column, and which match columns to show
    inserted = zeros(Int, M + 1)
    here = zeros(Int, M + 1)
    used = fill(all_consensus, M)
    for tr in traces
        fill!(here, 0)
        for z in 2:length(tr)
            st = tr.st[z]
            if st == State.I
                here[tr.k[z] + 1] += 1
            elseif st == State.N
                here[1] += tr.st[z - 1] == State.N
            elseif st == State.C
                here[M + 1] += tr.st[z - 1] == State.C
            elseif st == State.M
                used[tr.k[z]] = true
            end
        end
        inserted .= max.(inserted, here)
    end
    trim && (inserted[1] = inserted[M + 1] = 0)
    # column of match state k; for unused ones, the last column before it
    column = zeros(Int, M + 1)
    alen = inserted[1]
    for k in 1:M
        column[k + 1] = alen + used[k]
        alen += used[k] + inserted[k + 1]
    end

    blank = fill(UInt8('.'), alen)
    for k in 1:M
        used[k] && (blank[column[k + 1]] = UInt8('-'))
    end
    rows = [copy(blank) for _ in traces]
    upper(x) = upperbyte(symbol(abc, x))
    lower(x) = lowerbyte(symbol(abc, x))
    unavailable = UInt8('~')
    pp = haspp ? OptAnnotation[idx < pp_from ? nothing : fill(UInt8('.'), alen) for idx in eachindex(traces)] : nothing
    pp_total = zeros(Float64, alen)
    pp_count = zeros(Int, alen)
    for (idx, tr) in enumerate(traces)
        seq, row = sequences[idx], rows[idx]
        row_pp = isnothing(pp) ? nothing : pp[idx]
        col = 1
        for z in 1:length(tr)
            st = tr.st[z]
            if st == State.M
                col = column[tr.k[z] + 1]
                row[col] = upper(seq[tr.i[z]])
                if !isnothing(row_pp)
                    row_pp[col] = encode_pp(tr.pp[z])
                    pp_total[col] += tr.pp[z]
                    pp_count[col] += 1
                end
                col += 1
            elseif st == State.D
                col = column[tr.k[z] + 1]
                used[tr.k[z]] && (row[col] = UInt8('-')) # may be marked as missing by a State.X before it
                col += 1
            elseif st == State.I || ((st == State.N || st == State.C) && tr.i[z] > 0)
                trim && (st != State.I || tr.k[z] in (0, M)) && continue
                row[col] = lower(seq[tr.i[z]])
                isnothing(row_pp) || (row_pp[col] = encode_pp(tr.pp[z]))
                col += 1
            elseif st == State.E
                col = column[M + 1] + 1
            elseif st == State.X
                if tr.st[z - 1] == State.B
                    last = column[tr.k[z + 1] + 1]
                    fill!(view(row, 1:last), unavailable)
                    col = last + 1
                else
                    fill!(view(row, col:alen), unavailable)
                    col = alen + 1
                end
            end
        end
    end

    msa = MSA(rows, collect(String, names))
    msa.alen = alen
    msa.rf = rf = fill(UInt8('.'), alen)
    for k in 1:M
        used[k] && (rf[column[k + 1]] = UInt8('x'))
    end
    if !isnothing(pp)
        msa.pp = pp
        msa.pp_cons = map(1:alen) do c
            pp_count[c] > 0 ? encode_pp(Float32(pp_total[c] / pp_count[c])) : UInt8('.')
        end
    end
    justify_insertions!(msa, abc, inserted, column, used, M)
    return msa
end

"Split insertions, moving their right half to the right; N-terminal ones move entirely."
function justify_insertions!(msa::MSA, abc::Alphabet, inserted, column, used, M::Int)
    code(c) = abc.inmap[c + 1]
    for idx in eachindex(msa.rows)
        row = msa.rows[idx]
        pp = maybe(pp -> pp[idx], msa.pp)
        for k in 0:(M - 1)
            inserted[k + 1] > 1 || continue
            left = column[k + 1] + 1
            right = column[k + 2] - used[k + 1]
            keep = k == 0 ? 0 : count(c -> isresidue(abc, code(c)), view(row, left:right)) ÷ 2
            to = right
            for from in right:-1:(left + keep)
                isgap(abc, code(row[from])) && continue
                row[to] = row[from]
                isnothing(pp) || (pp[to] = pp[from])
                to -= 1
            end
            for c in to:-1:(left + keep)
                row[c] = UInt8('.')
                isnothing(pp) || (pp[c] = UInt8('.'))
            end
        end
    end
    return msa
end

"The alignment that `hmmbuild -O` saves: the input as the model sees it."
function processed_alignment(built::BuildResult)
    pre = built.msa
    msa = align_traces(pre.rows, pre.names, built.traces, built.hmm.M, built.hmm.abc)
    msa.name, msa.desc, msa.acc = pre.name, pre.desc, pre.acc
    msa.weights = copy(pre.weights)
    msa.has_weights = pre.has_weights
    return msa
end
