# Mixture Dirichlet priors for estimating model parameters from counts.

struct DirichletMixture
    q::Vector{Float64}          # mixture coefficients
    alpha::Matrix{Float64}      # one column of pseudocounts per component
    alpha_sum::Vector{Float64}
    # parts of the log likelihood that do not depend on the counts
    log_q::Vector{Float64}
    gamma_alpha::Matrix{Float64}
    postq::Vector{Float64}      # work space
    gamma_c::Vector{Float64}    # work space
end

function DirichletMixture(q, alpha::Matrix{Float64})
    return DirichletMixture(
        q, alpha, [kahan_sum(a) for a in eachcol(alpha)], log.(q), log_gamma.(alpha),
        similar(q), zeros(size(alpha, 1)),
    )
end
DirichletMixture(alpha::Vector{Float64}) = DirichletMixture([1.0], reshape(alpha, :, 1))
Base.copy(d::DirichletMixture) =
    DirichletMixture(d.q, d.alpha, d.alpha_sum, d.log_q, d.gamma_alpha, similar(d.postq), similar(d.gamma_c))

"Posterior probability of each mixture component given counts `c`, in `d.postq`."
function posterior_components!(d::DirichletMixture, c::AbstractVector{Float64})
    K, Q = size(d.alpha)
    for a in 1:K
        d.gamma_c[a] = log_gamma(c[a] + 1.0)
    end
    @inbounds for k in 1:Q
        sum1 = sum2 = sum3 = logp = 0.0
        for a in 1:K
            alpha = d.alpha[a, k]
            sum1 += c[a] + alpha
            sum2 += alpha
            sum3 += c[a]
            logp += log_gamma(alpha + c[a]) - d.gamma_c[a] - d.gamma_alpha[a, k]
        end
        logp += log_gamma(sum2) + log_gamma(sum3 + 1.0) - log_gamma(sum1)
        d.postq[k] = d.log_q[k] + logp
    end
    denom = log_sum(d.postq)
    d.postq .= exp.(d.postq .+ -1.0 * denom)
    return normalize!(d.postq)
end

"Replace the counts `counts` by mean posterior estimates of the probabilities."
function estimate!(counts::AbstractVector{Float32}, d::DirichletMixture, c::Vector{Float64}, p::Vector{Float64})
    K, Q = size(d.alpha)
    resize!(c, K)
    resize!(p, K)
    c .= counts
    if Q == 1
        d.postq[1] = 1.0
    else
        posterior_components!(d, c)
    end
    total = kahan_sum(c)
    fill!(p, 0.0)
    @inbounds for k in 1:Q, a in 1:K
        p[a] += d.postq[k] * (c[a] + d.alpha[a, k]) / (total + d.alpha_sum[k])
    end
    normalize!(p)
    counts .= p
    return counts
end

struct Prior
    from_match::DirichletMixture
    from_insert::DirichletMixture
    from_delete::DirichletMixture
    match::DirichletMixture
    insert::DirichletMixture
end

function amino_prior()
    q = [0.178091, 0.056591, 0.0960191, 0.0781233, 0.0834977, 0.0904123, 0.114468, 0.0682132, 0.234585]
    # runic: off
    alpha = [
        0.270671 0.021465 0.561459 0.070143 0.041103 0.115607 0.093461 0.452171 0.005193
        0.039848 0.010300 0.045448 0.011140 0.014794 0.037381 0.004737 0.114613 0.004039
        0.017576 0.011741 0.438366 0.019479 0.005610 0.012414 0.387252 0.062460 0.006722
        0.016415 0.010883 0.764167 0.094657 0.010216 0.018179 0.347841 0.115702 0.006121
        0.014268 0.385651 0.087364 0.013162 0.153602 0.051778 0.010822 0.284246 0.003468
        0.131916 0.016416 0.259114 0.048038 0.007797 0.017255 0.105877 0.140204 0.016931
        0.012391 0.076196 0.214940 0.077000 0.007175 0.004911 0.049776 0.100358 0.003647
        0.022599 0.035329 0.145928 0.032939 0.299635 0.796882 0.014963 0.550230 0.002184
        0.020358 0.013921 0.762204 0.576639 0.010849 0.017074 0.094276 0.143995 0.005019
        0.030727 0.093517 0.247320 0.072293 0.999446 0.285858 0.027761 0.700649 0.005990
        0.015315 0.022034 0.118662 0.028240 0.210189 0.075811 0.010040 0.276580 0.001473
        0.048298 0.028593 0.441564 0.080372 0.006127 0.014548 0.187869 0.118569 0.004158
        0.053803 0.013086 0.174822 0.037661 0.013021 0.015092 0.050018 0.097470 0.009055
        0.020662 0.023011 0.530840 0.185037 0.019798 0.011382 0.110039 0.126673 0.003630
        0.023612 0.018866 0.465529 0.506783 0.014509 0.012696 0.038668 0.143634 0.006583
        0.216147 0.029156 0.583402 0.073732 0.012049 0.027535 0.119471 0.278983 0.003172
        0.147226 0.018153 0.445586 0.071587 0.035799 0.088333 0.065802 0.358482 0.003690
        0.065438 0.036100 0.227050 0.042532 0.180085 0.944340 0.025430 0.661750 0.002967
        0.003758 0.071770 0.029510 0.011254 0.012744 0.004373 0.003215 0.061533 0.002772
        0.009621 0.419641 0.121090 0.028723 0.026466 0.016741 0.018742 0.199373 0.002686
    ]
    # runic: on
    insert = [
        681.0, 120.0, 623.0, 651.0, 313.0, 902.0, 241.0, 371.0, 687.0, 676.0,
        143.0, 548.0, 647.0, 415.0, 551.0, 926.0, 623.0, 505.0, 102.0, 269.0,
    ]
    return Prior(
        DirichletMixture([0.7939, 0.0278, 0.0135]), DirichletMixture([0.1551, 0.1331]),
        DirichletMixture([0.9002, 0.563]), DirichletMixture(q, alpha), DirichletMixture(insert),
    )
end

function nucleic_prior()
    # runic: off
    alpha = [
        0.16 0.09 1.29 1.74
        0.45 0.03 0.40 1.49
        0.12 0.09 6.58 1.57
        0.39 0.04 0.51 1.95
    ]
    # runic: on
    return Prior(
        DirichletMixture([2.0, 0.1, 0.1]), DirichletMixture([0.12, 0.4]), DirichletMixture([0.5, 1.0]),
        DirichletMixture([0.24, 0.26, 0.08, 0.42], alpha), DirichletMixture(ones(4)),
    )
end

function laplace_prior(abc::Alphabet)
    plus_one(n) = DirichletMixture(ones(n))
    return Prior(plus_one(3), plus_one(2), plus_one(2), plus_one(abc.K), plus_one(abc.K))
end

"The prior called `name`: `:dirichlet`, `:laplace`, or `:none`, which gives `nothing`."
function prior_for(abc::Alphabet, name::Symbol = :dirichlet)
    name === :none && return nothing
    name === :laplace && return laplace_prior(abc)
    return isnucleic(abc) ? nucleic_prior() : amino_prior()
end

"Convert the counts in `hmm` to probabilities."
function estimate_parameters!(hmm::ProfileHMM, prior::Prior)
    c = Float64[]
    p = Float64[]
    t = hmm.transitions
    M = hmm.M
    for k in 1:(M + 1)
        estimate!(view(t, MM:MD, k), prior.from_match, c, p)
        estimate!(view(t, IM:II, k), prior.from_insert, c, p)
        2 <= k <= M && estimate!(view(t, DM:DD, k), prior.from_delete, c, p)
        k >= 2 && estimate!(view(hmm.match, :, k), prior.match, c, p)
        estimate!(view(hmm.insert, :, k), prior.insert, c, p)
    end
    t[MD, M + 1] = 0
    normalize!(view(t, MM:MD, M + 1))
    for k in (1, M + 1)
        t[DM, k] = 1
        t[DD, k] = 0
    end
    hmm.match[:, 1] .= 0
    hmm.match[1, 1] = 1
    return hmm
end

"Without a prior, probabilities are the observed frequencies."
function estimate_parameters!(hmm::ProfileHMM, ::Nothing)
    t = hmm.transitions
    M = hmm.M
    for k in 1:(M + 1)
        foreach(r -> normalize!(view(t, r, k)), (MM:MD, IM:II, DM:DD))
        normalize!(view(hmm.match, :, k))
        normalize!(view(hmm.insert, :, k))
    end
    t[DM, M + 1] = 1
    t[DD, M + 1] = 0
    if t[MD, M + 1] > 0 # no counts at the last node
        t[MM:MD, M + 1] .= (0.5f0, 0.5f0, 0.0f0)
    end
    return hmm
end
estimate!(counts::AbstractVector{Float32}, ::Nothing, c, p) = normalize!(counts)
match_prior(prior::Prior) = prior.match
match_prior(::Nothing) = nothing
