# Iterative searches: the hits of each round make the model of the next one.

"""
    SearchRound

One round of an iterative search, which has these fields:
- `iteration`: number of the round, from 1
- `hmm`: the [`ProfileHMM`](@ref) of this round
- `result`: the [`SearchResult`](@ref) of the search with it
- `msa`: alignment of the query and the significant hits, which makes the model of the next round
- `targets`: number of significant targets
- `new_targets`: number of those that were not significant in the previous round
- `converged`: whether there are neither new targets nor more domains, so that this is the last round
"""
struct SearchRound
    iteration::Int
    hmm::ProfileHMM
    result::SearchResult
    msa::MSA
    targets::Int
    new_targets::Int
    converged::Bool
end
function Base.show(io::IO, r::SearchRound)
    print(io, "SearchRound(", r.iteration, ", ", r.targets, " significant targets, ", r.new_targets, " of them new")
    return print(io, r.converged ? ", converged)" : ")")
end

const DEFAULT_ROUND_INCE = 0.001 # inclusion threshold
const MODEL_OPTIONS = (:fragthresh, :weights, :wid, :neff, :ere, :esigma, :eid, :prior)

"""
    search_iteratively(query::Sequence, sequences; N=5, incE=0.001, incdomE=0.001, kws...)

Search for sequences similar to `query`, align the significant ones, and search again with a
profile HMM of the alignment, as `jackhmmer` does. This goes on until no new sequences are
found, for up to `N` rounds. Returns a vector with the [`SearchRound`](@ref)s.

A sequence is significant if its E-value is at most `incE`, and a domain if it is at most
`incdomE`. The first round takes the arguments of a [`search`](@ref) with a sequence. The models of
the others are built with these options, explained in [`build`](@ref): `fragthresh`, `weights`,
`wid`, `neff`, `ere`, `esigma`, `eid` and `prior`. Those that control the calibration of E-values,
such as `seed`, and the thresholds of the search apply to all rounds.
"""
function search_iteratively(query::Sequence, sequences; kws...)
    rounds = SearchRound[]
    search_iteratively(r -> push!(rounds, r), query, sequences; kws...)
    return rounds
end

"""
    search_iteratively(f, query, sequences; kws...)

Call `f(round)` after each round.
"""
function search_iteratively(
        f, query::Sequence, sequences;
        N::Integer = 5, threads::Integer = Threads.nthreads(), incE = nothing, incT = nothing, incdomE = nothing, incdomT = nothing, kws...,
    )
    forscores, kws = take_options(kws, SCORE_SYSTEM_OPTIONS)
    calibration, kws = take_options(kws, CALIBRATION_OPTIONS)
    formodel, kws = take_options(kws, MODEL_OPTIONS)
    options = SearchOptions(; round_inclusion(; incE, incT, incdomE, incdomT)..., seed = get(calibration, :seed, 42), kws...)
    options.cutoffs === :none || throw(ArgumentError("iterative searches do not take thresholds from models"))
    system = ScoreSystem(something(query.abc, AMINO); forscores...)
    return search_iteratively(f, query, sequences, system, BuildOptions(; columns = :hand, formodel..., calibration...), options, N, threads)
end

"The thresholds of inclusion of an iterative search. The default ones are more strict than those of other searches."
function round_inclusion(; incE = nothing, incT = nothing, incdomE = nothing, incdomT = nothing)
    return (;
        incE = isnothing(incT) ? something(incE, DEFAULT_ROUND_INCE) : incE, incT,
        incdomE = isnothing(incdomT) ? something(incdomE, DEFAULT_ROUND_INCE) : incdomE, incdomT,
    )
end

function search_iteratively(
        f, query::Sequence, sequences, system::ScoreSystem, model_options::BuildOptions, options::SearchOptions, N::Integer, threads::Integer,
    )
    check_option(N > 0, :N, "positive")
    query = digitized(query, system.abc)
    hmm = build(query, system; model_options.calibration...)
    database = open_database(sequences, hmm.abc)
    previous, nprevious = Set{String}(), 1
    for iteration in 1:N
        result = only(search_batch([SequenceQuery(query, hmm, previous)], database, hmm.abc, options, max(1, Int(threads))))
        included = [h.name for h in result if h.included]
        targets, new_targets = Set(included), count(!in(previous), included)
        msa = align_round(result, iteration)
        converged = new_targets == 0 && nseq(msa) <= nprevious
        f(SearchRound(iteration, hmm, result, msa, length(targets), new_targets, converged))
        (converged || iteration == N) && break
        hmm = build_with_traces(msa, msa.name, model_options).hmm
        previous, nprevious = targets, nseq(msa)
    end
    return nothing
end

"Alignment of the query and the significant hits. Its reference annotation marks the model columns."
function align_round(result::SearchResult, iteration::Int)
    msa = digitize!(MSA(result; with_query = true, program = "jackhmmer")::MSA, result.query.abc::Alphabet)
    msa.name = string(msa.name, "-i", iteration)
    return msa
end
