# Options for searching DNA.

"""
Options of a search of DNA. The constructor takes the keyword arguments of [`search_dna`](@ref).
"""
struct DNAOptions
    search::SearchOptions           # thresholds have other defaults than in a protein search
    strand::Symbol                  # :both, :watson or :crick
    # maximum length of hits, or the probability that they are longer, instead of those of the model
    w_length::Union{Int,Nothing}
    w_beta::Union{Float64,Nothing}
end

const SSV_THRESHOLD = 0.02
const MAX_SCAN_THRESHOLD = 0.3      # when the targets are models, with `max`
const DNA_VITERBI_THRESHOLD = 3e-3
const DNA_FORWARD_THRESHOLD = 3e-5
const DNA_THRESHOLDS = (SSV_THRESHOLD, DNA_VITERBI_THRESHOLD, DNA_FORWARD_THRESHOLD)

"""
The options to search sequences, or models if `scan` is `true`: a default is different.
"""
function DNAOptions(
    scan::Bool=false; watson::Bool=false, crick::Bool=false, w_length=nothing, w_beta=nothing,
    max::Bool=false, F1=nothing, F2=nothing, F3=nothing, nobias::Bool=false, options...,
)
    exclusive(; watson, crick)
    isnothing(w_beta) || 0 <= w_beta <= 1 || throw(ArgumentError("`w_beta` must be between 0 and 1"))
    isnothing(w_length) || w_length >= 4 || throw(ArgumentError("`w_length` must be at least 4"))
    thresholds = Pair{Symbol,Any}[]
    for (name, value) in options
        name in (:E, :T, :incE, :incT, :cut_ga, :cut_nc, :cut_tc, :nonull2, :Z, :seed) ||
            throw(ArgumentError("unknown option for a search of DNA: $name"))
        push!(thresholds, name => value)
    end
    SearchOptions(; max, F1, F2, F3, nobias, thresholds...) # throws if they are not compatible
    search = SearchOptions(;
        # not even `max` turns it off
        F1=something(F1, max && scan ? MAX_SCAN_THRESHOLD : SSV_THRESHOLD),
        F2=something(F2, max ? 1 : DNA_VITERBI_THRESHOLD), F3=something(F3, max ? 1 : DNA_FORWARD_THRESHOLD),
        nobias=nobias || max, thresholds...,
    )
    return DNAOptions(search, watson ? :watson : crick ? :crick : :both, w_length, w_beta)
end
