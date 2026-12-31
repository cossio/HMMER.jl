# Relative sequence weights: Henikoff & Henikoff position-based weights, computed on
# consensus columns only (Easel's `esl_msaweight`).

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

"Set position-based weights, which sum to the number of sequences."
function position_based_weights!(msa::MSA)
    abc = msa.abc
    n = nseq(msa)
    n == 1 && (msa.weights[1] = 1.0; return msa)
    minspan = ceil(Int, 0.5f0 * Float32(msa.alen))
    ct = zeros(Int32, abc.Kp, msa.alen)
    cols = Int[]
    if n > PB_SAMPLE_THRESHOLD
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
    normalize!(msa.weights)
    msa.weights .*= Float64(n)
    msa.has_weights = true
    return msa
end
