# Options for searching DNA.

"""
Options for the seeds of the search in a database of `makehmmerdb`, named like those of
`nhmmer`. Scores are in bits here; see [`nhmmer`](@ref).
"""
Base.@kwdef struct SeedOptions
    max_depth::Int = 15             # longest seeds
    sc_thresh::Float64 = 14         # score of a seed
    sc_density::Float64 = 0.75      # least score per residue
    drop_max_len::Int = 4           # give up after as many residues ...
    drop_lim::Float64 = 0.3         # ... with scores this far from the best one
    req_pos::Int = 5                # consecutive residues with positive scores that a seed needs
    consens_match::Int = 11         # as many consecutive matches to the consensus are a seed too
    ssv_length::Int = 100           # residues around a seed in which it can extend
end

"""
Options of a search of DNA. The constructor takes the keyword arguments of [`search_dna`](@ref).
"""
struct DNAOptions
    search::SearchOptions           # thresholds have other defaults than in a protein search
    strand::Symbol                  # :both, :watson or :crick
    # maximum length of hits, or the probability that they are longer, instead of those of the model
    w_length::Union{Int,Nothing}
    w_beta::Union{Float64,Nothing}
    seeds::SeedOptions              # only for databases made by `makehmmerdb`
end

const SSV_THRESHOLD = 0.02
const SEEDED_SSV_THRESHOLD = 0.03   # for databases made by `makehmmerdb`
const MAX_SCAN_THRESHOLD = 0.3      # when the targets are models, with `max`
const DNA_VITERBI_THRESHOLD = 3e-3
const DNA_FORWARD_THRESHOLD = 3e-5
const DNA_THRESHOLDS = (SSV_THRESHOLD, DNA_VITERBI_THRESHOLD, DNA_FORWARD_THRESHOLD)

"""
The options for `targets`, as [`dna_targets`](@ref) or [`open_dna_models`](@ref) return them:
some defaults depend on their kind.
"""
function DNAOptions(
    targets=nothing; watson::Bool=false, crick::Bool=false, w_length=nothing, w_beta=nothing,
    max::Bool=false, F1=nothing, F2=nothing, F3=nothing, nobias::Bool=false, options...,
)
    exclusive(; watson, crick)
    isnothing(w_beta) || 0 <= w_beta <= 1 || throw(ArgumentError("`w_beta` must be between 0 and 1"))
    isnothing(w_length) || w_length >= 4 || throw(ArgumentError("`w_length` must be at least 4"))
    max && targets isa FMDatabase && fail("`max` cannot be used to search a database made by makehmmerdb")
    seeds, thresholds = Pair{Symbol,Any}[], Pair{Symbol,Any}[]
    for (name, value) in options
        if startswith(String(name), "seed_")
            push!(seeds, Symbol(chopprefix(String(name), "seed_")) => value)
        elseif name in (:E, :T, :incE, :incT, :cut_ga, :cut_nc, :cut_tc, :nonull2, :Z, :seed)
            push!(thresholds, name => value)
        else
            throw(ArgumentError("unknown option for a search of DNA: $name"))
        end
    end
    SearchOptions(; max, F1, F2, F3, nobias, thresholds...) # throws if they are not compatible
    search = SearchOptions(;
        # not even `max` turns it off
        F1=something(F1, targets isa FMDatabase ? SEEDED_SSV_THRESHOLD : max && targets isa DNAModelDatabase ? MAX_SCAN_THRESHOLD : SSV_THRESHOLD),
        F2=something(F2, max ? 1 : DNA_VITERBI_THRESHOLD), F3=something(F3, max ? 1 : DNA_FORWARD_THRESHOLD),
        nobias=nobias || max, thresholds...,
    )
    return DNAOptions(search, watson ? :watson : crick ? :crick : :both, w_length, w_beta, SeedOptions(; seeds...))
end
