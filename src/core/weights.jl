# Relative sequence weights (Easel's `esl_msaweight`).

# --- Henikoff & Henikoff position-based weights, computed on consensus columns only ---

const PB_SAMPLE_THRESHOLD = 50000   # deeper alignments define consensus columns by sampling
const PB_SAMPLE_SIZE = 10000
const PB_MAX_FRAGMENTS = 5000       # reject the sample if it has more fragments than this

"First and last residue of a row; the whole row if it is not a fragment."
function residue_span(row::Vector{UInt8}, abc::Alphabet, minspan::Int)
    l = something(findfirst(x -> isresidue(abc, x), row), length(row) + 1)
    r = something(findlast(x -> isresidue(abc, x), row), 0)
    isfragment = r - l + 1 < minspan
    return isfragment ? (l, r, true) : (1, length(row), false)
end

function count_columns!(ct::Matrix{Int32}, row::Vector{UInt8}, l::Int, r::Int)
    @inbounds for col in l:r
        ct[row[col] + 1, col] += Int32(1)
    end
    return ct
end

"Columns where less than half of the symbols are gaps."
function consensus_columns(ct::Matrix{Int32}, abc::Alphabet)
    return filter(axes(ct, 2)) do col
        total = sum(view(ct, 1:(abc.Kp - 2), col))
        Float32(ct[abc.K + 1, col]) / Float32(total) < 0.5f0
    end
end

"Scale weights to sum to the number of sequences."
function normalize_weights!(msa::MSA)
    normalize!(msa.weights)
    msa.weights .*= Float64(nseq(msa))
    msa.has_weights = true
    return msa
end

"""
Set position-based weights, which sum to the number of sequences. Consensus columns are those
of the reference annotation if `use_rf`, and are otherwise determined from the residues.
"""
function position_based_weights!(msa::MSA; use_rf::Bool = false)
    abc = msa.abc::Alphabet
    n = nseq(msa)
    n == 1 && (msa.weights[1] = 1.0; return msa)
    minspan = ceil(Int, 0.5f0 * Float32(msa.alen))
    ct = zeros(Int32, abc.Kp, msa.alen)
    cols = Int[]
    if use_rf && !isnothing(msa.rf)
        cols = reference_columns(msa)
    elseif n > PB_SAMPLE_THRESHOLD
        nfrag = 0
        for idx in deal(MersenneRNG64(42), PB_SAMPLE_SIZE, n)
            l, r, isfragment = residue_span(msa.rows[idx + 1], abc, minspan)
            nfrag += isfragment
            count_columns!(ct, msa.rows[idx + 1], l, r)
        end
        nfrag <= PB_MAX_FRAGMENTS && (cols = consensus_columns(ct, abc))
        fill!(ct, 0)
    end
    for row in msa.rows
        l, r, _ = residue_span(row, abc, minspan)
        count_columns!(ct, row, l, r)
    end
    isempty(cols) && (cols = consensus_columns(ct, abc))
    isempty(cols) && (cols = collect(1:(msa.alen)))

    # contribution of residue a in consensus column j
    contribution = zeros(Float64, abc.Kp, length(cols))
    for (j, col) in enumerate(cols)
        distinct = count(>(0), view(ct, 1:(abc.K), col))
        for a in 1:(abc.K)
            ct[a, col] > 0 && (contribution[a, j] = 1.0 / Float64(distinct * ct[a, col]))
        end
    end
    for (idx, row) in enumerate(msa.rows)
        w = 0.0
        len = 0
        @inbounds for j in eachindex(cols)
            a = row[cols[j]]
            w += contribution[a + 1, j]
            len += a < abc.K
        end
        msa.weights[idx] = len > 0 ? w / len : w
    end
    return normalize_weights!(msa)
end

"Columns marked as consensus in the reference annotation."
function reference_columns(msa::MSA)
    abc = msa.abc::Alphabet
    return findall(c -> abc.inmap[c + 1] != gapcode(abc), msa.rf::Annotation)
end

# --- other weighting schemes ---

"Set Gerstein/Sonnhammer/Chothia weights, from the branch lengths of a UPGMA tree."
function tree_weights!(msa::MSA)
    n = nseq(msa)
    n == 1 && (msa.weights[1] = 1.0; return msa)
    abc = msa.abc::Alphabet
    D = zeros(n, n)
    for i in 1:n, j in (i + 1):n
        D[j, i] = D[i, j] = 1.0 - pairwise_identity(abc, msa.rows[i], msa.rows[j])
    end
    tree = upgma!(D)
    size_of = zeros(Int, n - 1)
    x = zeros(n - 1) # total branch length below each node; later, the weight to share out below it
    below(child) = child > 0 ? x[child] : 0.0
    leaves(child) = child > 0 ? size_of[child] : 1
    for v in (n - 1):-1:1
        l, r = tree.left[v], tree.right[v]
        size_of[v] = leaves(l) + leaves(r)
        x[v] = tree.left_length[v] + tree.right_length[v]
        l > 0 && (x[v] += x[l])
        r > 0 && (x[v] += x[r])
    end
    x[1] = 0.0
    for v in 1:(n - 1)
        l, r = tree.left[v], tree.right[v]
        lw = tree.left_length[v] + below(l)
        rw = tree.right_length[v] + below(r)
        if lw + rw == 0 # all the sequences below are identical
            lx = l > 0 ? x[v] * (size_of[l] / size_of[v]) : x[v] / size_of[v]
            rx = r > 0 ? x[v] * (size_of[r] / size_of[v]) : x[v] / size_of[v]
        else
            lx = x[v] * lw / (lw + rw)
            rx = x[v] * rw / (lw + rw)
        end
        for (child, w) in ((l, lx + tree.left_length[v]), (r, rx + tree.right_length[v]))
            child > 0 ? (x[child] = w) : (msa.weights[-child] = w)
        end
    end
    return normalize_weights!(msa)
end

"Share a weight of 1 among the sequences of each cluster, as for the BLOSUM matrices."
function cluster_weights!(msa::MSA, maxid::Float64)
    nseq(msa) == 1 && (msa.weights[1] = 1.0; return msa)
    cluster, n = single_linkage(msa, maxid)
    members = zeros(Int, n)
    foreach(c -> members[c] += 1, cluster)
    msa.weights .= 1.0 ./ getindex.(Ref(members), cluster)
    return normalize_weights!(msa)
end
