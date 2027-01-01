# Summary statistics of a model, and the data to draw its logo.

"Average composition of the match states, weighted by how often they are used."
function match_composition(hmm::ProfileHMM)
    mocc, _ = occupancy(hmm)
    p = zeros(Float32, hmm.abc.K)
    for k in 2:(hmm.M + 1)
        p .+= view(hmm.match, :, k) .* mocc[k]
    end
    return normalize!(p)
end

function entropy(p::AbstractVector{Float32})
    H = 0f0
    for x in p
        x > 0 && (H -= x * log2(x))
    end
    return H
end

"""
    model_statistics(hmm) -> NamedTuple

Summary statistics of a profile HMM, as `hmmstat` prints them. All are in bits:
- `relent`: mean relative entropy of the match states to the background frequencies. This is the
  score expected for each aligned residue.
- `info`: mean information content of the match states
- `position_relent`: mean relative entropy by position, taking into account gaps
- `composition_kld`: relative entropy of the average composition of the model to the background
  frequencies
"""
function model_statistics(hmm::ProfileHMM)
    bg = Background(hmm.abc)
    M, t = hmm.M, hmm.transitions
    mocc, _ = occupancy(hmm)
    emissions = sum(mocc[k] * relative_entropy(view(hmm.match, :, k), bg.f) for k in 2:(M + 1); init=0.0)
    emissions /= kahan_sum(view(mocc, 2:(M + 1)))
    gaps = 0.0
    score(row, k) = log(Float64(t[row, k] / bg.p1))
    for k in 2:M
        m = mocc[k] * t[MM, k] * score(MM, k)
        i = mocc[k] * t[MI, k] * (score(MM, k) + score(IM, k))
        d = (1.0 - mocc[k]) * t[DM, k] * score(DM, k)
        gaps += (m + i + d) / LOG2
    end
    gaps /= kahan_sum(view(mocc, 3:(M + 1)))
    return (
        relent=mean_match_relative_entropy(hmm, bg),
        info=entropy(bg.f) - sum(entropy(view(hmm.match, :, k)) for k in 2:(M + 1)) / M,
        position_relent=emissions + gaps,
        composition_kld=relative_entropy(match_composition(hmm), bg.f),
    )
end

"""
    logo(hmm; height=:relent_all) -> NamedTuple

The data to draw a logo of a profile HMM, as `hmmlogo` computes it:
- `heights`: height of each residue, in bits, as a matrix with a row for each residue of the
  alphabet and a column for each match state
- `relent`: relative entropy of each match state, in bits
- `max_height`: the largest relative entropy that a match state can have
- `insert_probability`, `insert_length`: probability of an insertion after each match state, and its
  expected length
- `occupancy`: probability that each match state is used

`height` chooses how the height of residues is computed:
- `:relent_all`: the relative entropy of the match state, divided among the residues by their
  probabilities
- `:relent_abovebg`: the same, divided only among the residues with probabilities above those
  of the background
- `:score`: the log-odds score of the residue, which can be negative
"""
function logo(hmm::ProfileHMM; height::Symbol=:relent_all)
    height in (:relent_all, :relent_abovebg, :score) ||
        throw(ArgumentError("height must be :relent_all, :relent_abovebg or :score, not $(repr(height))"))
    M, K, t = hmm.M, hmm.abc.K, hmm.transitions
    f = Background(hmm.abc).f
    heights = zeros(Float32, K, M)
    relent = zeros(Float32, M)
    for k in 1:M
        p = view(hmm.match, :, k + 1)
        scores = Float32[LOG2R * log(Float64(p[x] / f[x])) for x in 1:K]
        above = 0f0
        for x in 1:K
            p[x] > 0 || continue
            relent[k] += p[x] * scores[x]
            scores[x] > 0 && (above += p[x])
        end
        for x in 1:K
            heights[x, k] = height === :score ? scores[x] :
                height === :relent_all ? relent[k] * p[x] :
                scores[x] > 0 ? relent[k] * p[x] / above : 0f0
        end
    end
    return (;
        heights, relent, max_height=Float32(LOG2R * log(1.0 / minimum(f))),
        insert_probability=Float32[k < M ? t[MI, k + 1] : 0 for k in 1:M],
        insert_length=Float32[k < M ? 1 / (1 - t[II, k + 1]) : 0 for k in 1:M],
        occupancy=first(occupancy(hmm))[2:end],
    )
end
