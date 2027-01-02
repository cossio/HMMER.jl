# Distributions of the scores of random sequences.

"Options of [`simulate_scores`](@ref) about the sequences and their scores."
struct SimulationOptions
    n::Int
    L::Int
    algorithm::Symbol
    mode::Symbol
    fast::Bool
    nu::Float32
    length_model::Bool
    background::Symbol
end

function SimulationOptions(;
        n::Integer = 1000, L::Integer = 100, algorithm::Symbol = :viterbi, mode::Symbol = :local, fast::Bool = false,
        nu::Real = 2.0, length_model::Bool = true, background::Symbol = :standard,
    )
    check_option(n > 0, :n, "positive")
    check_option(L > 0, :L, "positive")
    check_choice(algorithm, :algorithm, (:viterbi, :forward, :hybrid, :msv))
    check_choice(background, :background, (:standard, :uniform, :composition))
    check_option(nu >= 1, :nu, "at least 1")
    (; islocal) = profile_mode(mode)
    if fast
        algorithm === :hybrid && throw(ArgumentError("there is no fast implementation of the hybrid algorithm"))
        islocal || throw(ArgumentError("the fast implementations only support local alignment"))
        nu == 2 || throw(ArgumentError("the fast implementations only support `nu=2`"))
    end
    return SimulationOptions(n, L, algorithm, mode, fast, nu, length_model, background)
end

"The background model that random sequences are drawn from."
function simulation_background(hmm::ProfileHMM, options::SimulationOptions)
    bg = Background(hmm.abc)
    options.background === :uniform && fill!(bg.f, 1 / hmm.abc.K)
    options.background === :composition && (bg.f .= match_composition(hmm))
    return set_length!(bg, options.L)
end

"""
    SimulatedScores

The scores of random sequences, in bits: what [`simulate_scores`](@ref) returns. It is a vector of
numbers, and has these fields:
- `hmm`: the [`ProfileHMM`](@ref)
- `algorithm`: the algorithm that computed the scores
- `location`, `slope`: parameters of the distribution that searches would assume for these scores,
  from a calibration like that of [`build`](@ref). The Hybrid algorithm has no location: it is `nothing`.
- `lengths`: length of the best alignment of each sequence, if it was asked for; empty otherwise

Use [`fit_scores`](@ref) to compare them with the parameters that fit the scores best.
"""
struct SimulatedScores <: AbstractVector{Float64}
    scores::Vector{Float64}
    hmm::ProfileHMM
    algorithm::Symbol
    location::Union{Float64, Nothing}
    slope::Float64
    lengths::Vector{Int}
end
Base.size(s::SimulatedScores) = size(s.scores)
Base.getindex(s::SimulatedScores, i::Int) = s.scores[i]
Base.IndexStyle(::Type{SimulatedScores}) = IndexLinear()

"""
    fit_scores(scores::SimulatedScores; slope=nothing, tail=0.02) -> (; location, slope)

Fit a distribution to simulated scores, by maximum likelihood: an exponential one to the best scores,
a fraction `tail` of them, for the Forward algorithm; and for the others a Gumbel one to all of them.
With `slope`, only the location is fitted.

For large `x`, the probability of a score above `x` is `exp(-slope * (x - location))` in a Gumbel
distribution. For Forward scores it is `tail * exp(-slope * (x - location))`, as the location is where
the tail starts: compare `location + log(tail) / slope` with the location of a calibration.
"""
function fit_scores(s::SimulatedScores; slope::Union{Real, Nothing} = nothing, tail::Real = 0.02)
    if s.algorithm !== :forward
        isnothing(slope) || return (; location = gumbel_fit_mu(s.scores, slope), slope)
        location, slope = gumbel_fit(s.scores)
        return (; location, slope)
    end
    check_option(0 < tail <= 1, :tail, "above 0 and up to 1")
    n = length(s)
    nbest = trunc(Int, n * tail)
    nbest > 0 || fail("there are no scores to fit in a fraction ", tail, " of ", n)
    best = partialsort(s.scores, (n - nbest + 1):n)
    location = first(best)
    return (; location, slope = @something slope 1 / (sum(x -> x - location, best) / length(best)))
end

"""
    simulate_scores(hmm; n=1000, L=100, options...) -> SimulatedScores

Scores, in bits, of `n` random sequences of length `L`, as `hmmsim` computes them. They tell whether
the E-values of a model can be trusted. The result is a vector, with more information in its fields:
see [`SimulatedScores`](@ref).

- `algorithm`: `:viterbi` for the best alignment, `:forward` for the sum over all alignments,
  `:msv` for the best ungapped alignments, or `:hybrid`, the largest element of the matrix of the
  Forward algorithm
- `mode`: `:local` and `:unilocal` for alignments to a part of the model, with one or any number of
  them in each sequence; `:glocal` and `:uniglocal` for alignments to the whole model
- `fast=false`: use the algorithms of database searches, which are less precise
- `nu=2.0`: for `:msv`, expected number of alignments in each sequence
- `length_model=true`: adjust the model to the length of the sequence
- `background`: composition of the sequences, and of the null model: `:standard`; `:uniform`; or
  `:composition`, that of the match states of the model
- `lengths=false`: also get the lengths of the best alignments; only for `:viterbi`, and not `fast`
- `EmL`, `EmN`, `EvL`, `EvN`, `EfL`, `EfN`, `Eft`: for the calibration, as in [`build`](@ref)
- `seed=0`: seed of the random numbers; 0 picks an arbitrary one. They are used first for the
  calibration and then for the sequences, as in `hmmsim`, so that these are the same for all algorithms
  only if their calibrations take sequences of the same length and number.
- `threads`: number of threads to use; by default, all the threads of the Julia session
"""
function simulate_scores(hmm::ProfileHMM; seed::Integer = 0, threads::Integer = Threads.nthreads(), lengths::Bool = false, kws...)
    calibration, kws = take_options(kws, CALIBRATION_OPTIONS)
    (; EmL, EmN, EvL, EvN, EfL, EfN, Eft) = BuildOptions(; calibration...).calibration
    options = SimulationOptions(; kws...)
    (; algorithm) = options
    rng = MersenneRNG(seed)
    bg = simulation_background(hmm, options)
    slope = calibrated_lambda(hmm, bg)
    location = if algorithm !== :hybrid
        p = SearchProfile(hmm, bg)
        algorithm === :forward ? calibrate_forward(rng, p, copy(bg), EfL, EfN, slope, Eft) :
            algorithm === :msv ? calibrate_msv(rng, p, copy(bg), EmL, EmN, slope) :
            calibrate_viterbi(rng, p, copy(bg), EvL, EvN, slope)
    end
    scores, alignment_lengths = random_sequence_scores(rng, hmm, bg, options, threads; lengths)
    return SimulatedScores(scores, hmm, algorithm, location, slope, alignment_lengths)
end

"The scores of random sequences, and the lengths of their Viterbi alignments if `lengths` is true."
function random_sequence_scores(rng::EaselRNG, hmm::ProfileHMM, bg::Background, options::SimulationOptions, threads::Integer; lengths::Bool)
    (; n, L) = options
    lengths && (options.fast || options.algorithm !== :viterbi) &&
        throw(ArgumentError("lengths of alignments are only available for Viterbi scores that are not `fast`"))
    (; islocal, multihit) = profile_mode(options.mode)
    lo = LogOdds(hmm, bg; islocal)
    xsc = SpecialScores(L; islocal, multihit)
    if !options.length_model
        p1 = Float32(350 / 351)
        xsc = SpecialScores(log(Float64(p1)), log(1.0 - p1), xsc.e_loop, xsc.e_move, islocal)
    end
    score! = options.fast ? fast_scorer(SearchProfile(hmm, bg), lo, options, xsc) : exact_scorer(lo, options, xsc)
    scores = Vector{Float64}(undef, n)
    alignment_lengths = zeros(Int, lengths ? n : 0)
    null = null_score(bg, L)
    # sequences are made in order, so that results don't depend on the number of threads
    for batch in Iterators.partition(1:n, 1024)
        sequences = [random_sequence!(Vector{UInt8}(undef, L), rng, bg.f) for _ in batch]
        parallel_foreach(() -> (Workspace(), GenericMatrix(lo.M, L)), length(batch), threads) do (ws, matrix), i
            sc = score!(ws, matrix, sequences[i])
            lengths && (alignment_lengths[batch[i]] = viterbi_path_length(matrix, lo, sequences[i], xsc))
            scores[batch[i]] = Float64(sc - null) / LOG2
        end
    end
    return scores, alignment_lengths
end

"The same as `maximum`, for matrices without NaN, but faster."
function highest(x::Matrix{Float32})
    m = -Inf32
    @inbounds @simd for i in eachindex(x)
        m = fast_max(m, x[i])
    end
    return m
end

"A function that scores a sequence, in nats, with the algorithms in log space."
function exact_scorer(lo::LogOdds, options::SimulationOptions, xsc::SpecialScores)
    (; algorithm, nu) = options
    nodes = NodeScores(lo)
    return function (_, matrix::GenericMatrix, dsq::Vector{UInt8})
        algorithm === :msv && return generic_msv_score(lo, dsq, nu)
        algorithm === :viterbi && return generic_score(fill_matrix!(fast_max, matrix, nodes, dsq, xsc), xsc)
        fill_matrix!(fast_logsum, matrix, nodes, dsq, xsc)
        return algorithm === :forward ? generic_score(matrix, xsc) : highest(matrix.M)
    end
end

"A function that scores a sequence, in nats, with the algorithms of database searches."
function fast_scorer(p::SearchProfile, lo::LogOdds, options::SimulationOptions, xsc::SpecialScores)
    (; algorithm, L) = options
    exact! = exact_scorer(lo, options, xsc)
    lm = LengthModel(
        L, xsc.e_loop > -Inf32, exp32(xsc.loop), exp32(xsc.move), exp32(xsc.e_loop), exp32(xsc.e_move),
        unbiased_byte(log32(3.0f0 / Float32(L + 3))), word(xsc.move),
    )
    return function (ws::Workspace, matrix::GenericMatrix, dsq::Vector{UInt8})
        sc = GC.@preserve dsq with_flush_to_zero() do
            algorithm === :msv ? msv_score(p, lm, ws.bytes, pointer(dsq), L) :
                algorithm === :viterbi ? viterbi_score(p, lm, ws.words, pointer(dsq), L) :
                forward!(ws.fwd_parser, p, lm, pointer(dsq), L, Val(false))
        end
        return sc == Inf32 ? exact!(ws, matrix, dsq) : sc # out of range
    end
end
