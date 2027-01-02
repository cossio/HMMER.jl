# Building a profile HMM from a multiple alignment.

# Target mean relative entropy per match state, in bits, that sets the effective number of
# sequences; raised for short models so that their total information is at least `esigma`.
const RE_TARGET_AMINO = 0.59
const RE_TARGET_NUCLEIC = 0.62

"""
    BuildOptions(; kwargs...)

Options to build a profile HMM from an alignment. The functions that build models take them as
keyword arguments; see [`build`](@ref) for their meaning.
"""
struct BuildOptions
    columns::Symbol                 # :fast or :hand
    symfrac::Float32
    fragthresh::Float64
    weights::Symbol                 # :pb, :gsc, :blosum or :none
    wid::Float64
    neff::Union{Symbol, Float64}     # :entropy, :clusters, :none, or a number
    ere::Union{Float64, Nothing}
    esigma::Float64
    eid::Float64
    prior::Symbol                   # :dirichlet, :laplace or :none
    popen::Union{Float64, Nothing}
    pextend::Union{Float64, Nothing}
    maxinsertlen::Union{Int, Nothing}
    w_beta::Float64
    w_length::Union{Int, Nothing}
    calibration::@NamedTuple{seed::Int, EmL::Int, EmN::Int, EvL::Int, EvN::Int, EfL::Int, EfN::Int, Eft::Float64}
end

function BuildOptions(;
        columns::Symbol = :fast, symfrac::Real = 0.5, fragthresh::Real = 0.5,
        weights::Symbol = :pb, wid::Real = 0.62,
        neff::Union{Symbol, Real} = :entropy, ere::Union{Real, Nothing} = nothing, esigma::Real = 45.0, eid::Real = 0.62,
        prior::Symbol = :dirichlet, popen::Union{Real, Nothing} = nothing, pextend::Union{Real, Nothing} = nothing,
        maxinsertlen::Union{Integer, Nothing} = nothing,
        w_beta::Real = 1.0e-7, w_length::Union{Integer, Nothing} = nothing,
        seed::Integer = 42, EmL::Integer = 200, EmN::Integer = 200, EvL::Integer = 200, EvN::Integer = 200,
        EfL::Integer = 100, EfN::Integer = 200, Eft::Real = 0.04,
    )
    check_choice(columns, :columns, (:fast, :hand))
    check_choice(weights, :weights, (:pb, :gsc, :blosum, :none))
    check_choice(prior, :prior, (:dirichlet, :laplace, :none))
    neff isa Symbol ? check_choice(neff, :neff, (:entropy, :clusters, :none)) : check_option(neff >= 0, :neff, "positive")
    foreach(check_fraction, (symfrac, fragthresh, wid, eid, w_beta), (:symfrac, :fragthresh, :wid, :eid, :w_beta))
    check_option(isnothing(ere) || ere > 0, :ere, "positive")
    check_option(esigma > 0, :esigma, "positive")
    check_gap_probabilities(popen, pextend)
    check_option(isnothing(maxinsertlen) || maxinsertlen >= 5, :maxinsertlen, "at least 5")
    check_option(0 <= seed <= typemax(UInt32), :seed, "at least 0, and fit in 32 bits")
    for (name, n) in pairs((; EmL, EmN, EvL, EvN, EfL, EfN))
        check_option(n > 0, name, "positive")
    end
    check_option(0 < Eft < 1, :Eft, "between 0 and 1")
    return BuildOptions(
        columns, symfrac, Float32(fragthresh), weights, wid, neff isa Symbol ? neff : Float64(neff), ere, esigma, eid, prior, popen, pextend,
        maxinsertlen, w_beta, w_length, (; seed, EmL, EmN, EvL, EvN, EfL, EfN, Eft),
    )
end

function check_missing_data(msa::MSA)
    for (name, row) in zip(msa.names, msa.rows)
        l = findfirst(x -> !ismissingdata(msa.abc, x), row)
        isnothing(l) && continue
        r = findlast(x -> !ismissingdata(msa.abc, x), row)
        any(x -> ismissingdata(msa.abc, x), view(row, l:r)) && fail(
            "alignment ", something(msa.name, ""), ", sequence ", name,
            ": has missing data characters (~) other than at fragment edges",
        )
    end
    return nothing
end

function checksum(msa::MSA)
    val = zero(UInt32)
    for row in msa.rows, x in row
        val += x
        val += val << 10
        val ⊻= val >> 6
    end
    val += val << 3
    val ⊻= val >> 11
    val += val << 15
    return val
end

"Turn the terminal gaps of sequences no longer than `threshold` of the alignment into missing data."
function mark_fragments!(msa::MSA, threshold = 0.5)
    missing_x = missingcode(msa.abc)
    for row in msa.rows
        count(x -> isresidue(msa.abc, x), row) <= threshold * msa.alen || continue
        l = something(findfirst(x -> isresidue(msa.abc, x), row), length(row) + 1)
        r = something(findlast(x -> isresidue(msa.abc, x), row), 0)
        fill!(view(row, 1:(l - 1)), missing_x)
        fill!(view(row, (r + 1):length(row)), missing_x)
    end
    return msa
end

"Columns in which at least `symfrac` of the weighted symbols are residues."
function assign_match_columns(msa::MSA, symfrac::Float32 = 0.5f0)
    r = zeros(Float32, msa.alen)
    total = zeros(Float32, msa.alen)
    for (row, w) in zip(msa.rows, msa.weights)
        @inbounds for col in eachindex(row)
            x = row[col]
            if isresidue(msa.abc, x)
                r[col] = Float32(r[col] + w)
                total[col] = Float32(total[col] + w)
            elseif isgap(msa.abc, x)
                total[col] = Float32(total[col] + w)
            end
        end
    end
    return Bool[r[col] > 0 && r[col] / total[col] >= symfrac for col in 1:(msa.alen)]
end

"In columns marked `m` in the model mask, replace residues by the unknown residue."
function apply_model_mask!(msa::MSA)
    isnothing(msa.mm) && return msa
    for col in findall(==(UInt8('m')), msa.mm), row in msa.rows
        if !isgap(msa.abc, row[col]) && !ismissingdata(msa.abc, row[col])
            row[col] = unknowncode(msa.abc)
        end
    end
    return msa
end

"Find the number of sequences that gives the model its target information content."
function effective_sequence_number(hmm::ProfileHMM, bg::Background, prior, options::BuildOptions)
    M = hmm.M
    target = (options.esigma - LOG2R * log(2.0 / (Float64(M) * Float64(M + 1)))) / M
    target = max(something(options.ere, isnucleic(hmm.abc) ? RE_TARGET_NUCLEIC : RE_TARGET_AMINO), target)
    counts = zeros(Float32, hmm.abc.K)
    c = Float64[]
    p = Float64[]
    function excess(neff) # only match emissions matter for the relative entropy
        scale = Float32(neff / hmm.nseq)
        kl = 0.0
        for k in 2:(M + 1)
            counts .= view(hmm.match, :, k) .* scale
            estimate!(counts, match_prior(prior), c, p)
            kl += relative_entropy(counts, bg.f)
        end
        return kl / M - target
    end
    return excess(Float64(hmm.nseq)) > 0 ? bisect(excess, 0.0, Float64(hmm.nseq), 0.01) : Float64(hmm.nseq)
end

"""
    BuildResult

A profile HMM and where it comes from: what [`build`](@ref)`(f, msas)` passes to `f`. It has these fields:
- `hmm`: the [`ProfileHMM`](@ref)
- `msa`: the [`MSA`](@ref) that it was built from as the model sees it, with the relative weights
  of the sequences, the terminal gaps of fragments as missing data, and masked residues as unknown

`MSA(result)` is the same alignment with the match states of the model marked in `rf`, and insertions
in lower case, as `hmmbuild -O` saves it. It is `nothing` if the model was made from a score matrix.
"""
struct BuildResult
    hmm::ProfileHMM
    msa::MSA
    traces::Vector{Trace}       # none if the model was made from a score matrix
end
Base.show(io::IO, r::BuildResult) = print(io, "BuildResult(", r.hmm, ", from ", r.msa, ")")
MSA(r::BuildResult) = isempty(r.traces) ? nothing : processed_alignment(r)

"Set the relative weights of the sequences."
function relative_weights!(msa::MSA, options::BuildOptions)
    options.weights === :pb && return position_based_weights!(msa; use_rf = options.columns === :hand)
    options.weights === :gsc && return tree_weights!(msa)
    options.weights === :blosum && return cluster_weights!(msa, options.wid)
    fill!(msa.weights, 1.0)
    return msa
end

"Which columns of the alignment become match states."
function model_columns(msa::MSA, options::BuildOptions)
    if options.columns === :hand
        isnothing(msa.rf) && fail("Alignment ", msa.name, " has no reference annotation line")
        ismatch = zeros(Bool, msa.alen)
        ismatch[reference_columns(msa)] .= true
        any(ismatch) || fail("Alignment ", msa.name, " has no annotated consensus columns - can't build a model.")
    else
        ismatch = assign_match_columns(msa, options.symfrac)
        any(ismatch) || fail(
            "Alignment ", msa.name, " has no consensus columns w/ > ", trunc(Int, 100 * options.symfrac),
            "% residues - can't build a model.",
        )
    end
    return ismatch
end

"Set the probabilities of opening and extending gaps to fixed values."
function fix_gap_parameters!(hmm::ProfileHMM, popen, pextend)
    t = hmm.transitions
    if !isnothing(popen)
        t[MM, :] .= 1.0 - 2 * popen
        t[MI:MD, :] .= popen
        t[MM, end] = 1.0 - popen
    end
    if !isnothing(pextend)
        t[[IM, DM], :] .= 1.0 - pextend
        t[[II, DD], :] .= pextend
    end
    t[MD, end] = 0
    t[DM, end] = 1
    t[DD, end] = 0
    return hmm
end

"Set the length of the windows in which nucleic models are aligned, from the options."
function set_max_length!(hmm::ProfileHMM, options::BuildOptions)
    isnucleic(hmm.abc) || return hmm
    hmm.max_length = if !isnothing(options.w_length) && options.w_length > 0
        options.w_length
    elseif options.w_beta == 0
        4 * hmm.M
    else
        maximum_length(hmm, options.w_beta)
    end
    return hmm
end

"The alphabet of an alignment: `abc`, if it is given, or the one of its residues."
function alignment_alphabet(msa::MSA, abc::Union{Alphabet, Nothing} = nothing)
    nseq(msa) >= 1 || fail("the alignment has no sequences")
    return @something abc guess_alphabet(msa) fail("couldn't guess the alphabet of the alignment")
end

"Build a model from an alignment. Keeps its annotated alignment too."
function build_with_traces(input::MSA, options::BuildOptions, abc::Alphabet = alignment_alphabet(input))
    msa = digitize!(copy_for_editing(input), abc)
    isnothing(msa.name) && fail("unable to name the HMM: the alignment has no name")
    check_missing_data(msa)
    chksum = checksum(msa)
    bg = Background(abc)
    prior = prior_for(abc, options.prior)

    relative_weights!(msa, options)
    mark_fragments!(msa, options.fragthresh)
    ismatch = model_columns(msa, options)
    M = count(ismatch)
    apply_model_mask!(msa)
    hmm = ProfileHMM(M, abc)
    traces = [trace_from_alignment(row, ismatch, abc) for row in msa.rows]
    for (row, w, tr) in zip(msa.rows, msa.weights, traces)
        count_trace!(hmm, row, Float32(w), tr)
    end
    hmm.nseq = nseq(msa)

    cols = findall(ismatch)
    pick(a) = maybe(a -> a[cols], a)
    hmm.map = cols
    hmm.rf = pick(msa.rf)
    hmm.mm = maybe(mm -> replace(mm[cols], UInt8('.') => UInt8('-')), msa.mm)
    hmm.cs = pick(msa.ss_cons)
    !isnothing(hmm.rf) && UInt8(' ') in hmm.rf && fail("input alignment contains an RF line with spaces")

    if !isnothing(options.maxinsertlen)
        t = hmm.transitions
        for k in 2:M
            t[II, k] = min(t[II, k], options.maxinsertlen * t[MI, k])
        end
    end
    hmm.eff_nseq = if options.neff === :entropy
        effective_sequence_number(hmm, bg, prior, options)
    elseif options.neff === :clusters
        last(single_linkage(msa, options.eid))
    elseif options.neff === :none
        hmm.nseq
    else
        options.neff
    end
    scale = Float32(Float64(hmm.eff_nseq) / hmm.nseq)
    hmm.transitions .*= scale
    hmm.match .*= scale
    hmm.insert .*= scale
    estimate_parameters!(hmm, prior)

    clean(s) = maybe(String ∘ rstrip, s)
    hmm.name = clean(msa.name)
    hmm.acc = clean(msa.acc)
    hmm.desc = clean(msa.desc)
    hmm.date = c_time()
    set_composition!(hmm)
    set_consensus!(hmm)
    tc1, tc2, ga1, ga2, nc1, nc2 = msa.cutoffs
    cutoff(a, b) = maybe(a -> (a, something(b, -99999.0f0)), a)
    hmm.ga = cutoff(ga1, ga2)
    hmm.tc = cutoff(tc1, tc2)
    hmm.nc = cutoff(nc1, nc2)

    calibrate!(hmm, bg; options.calibration...)
    for k in 1:(M - 1)
        ismasked(hmm, k) && (hmm.match[:, k + 1] .= bg.f)
    end
    set_max_length!(hmm, options)
    hmm.checksum = chksum
    isnothing(options.popen) && isnothing(options.pextend) || fix_gap_parameters!(hmm, options.popen, options.pextend)
    return BuildResult(hmm, msa, traces)
end

"A copy of an alignment whose rows and weights can be changed."
copy_for_editing(msa::MSA) = with_fields(msa; rows = copy.(msa.rows), weights = copy(msa.weights))

"The current time in the format of C's `ctime`."
function c_time(t::DateTime = now())
    return string(
        dayabbr(t), ' ', monthabbr(t), ' ', lpad(day(t), 2), ' ', Dates.format(t, "HH:MM:SS"), ' ', year(t),
    )
end

"The model of an alignment that has only one sequence, from a score matrix."
function build_single(input::MSA, options::BuildOptions, abc::Alphabet, system::ScoreSystem)
    msa = digitize!(copy_for_editing(input), abc)
    isnothing(msa.name) && (msa.name = first(msa.names))
    hmm = sequence_model(Sequence(msa, 1), system)
    hmm.eff_nseq = 1
    calibrate!(hmm, Background(hmm.abc); options.calibration...)
    set_max_length!(hmm, options)
    return BuildResult(hmm, msa, Trace[])
end

"""
The options to build models of alphabet `abc` and, with `singlemx`, the scores for alignments of a
single sequence. Then the probabilities of gaps are fixed for all alignments, as in HMMER.
"""
function build_recipe(abc::Alphabet; singlemx::Bool = false, mx = nothing, mxfile = nothing, popen = nothing, pextend = nothing, options...)
    exclusive(; mx, mxfile)
    singlemx || return BuildOptions(; popen, pextend, options...), nothing
    popen = something(popen, isnucleic(abc) ? DNA_GAP_OPEN : 0.02)
    pextend = something(pextend, isnucleic(abc) ? DNA_GAP_EXTEND : 0.4)
    return BuildOptions(; popen, pextend, options...), ScoreSystem(abc; popen, pextend, mx, mxfile)
end

"""
    build(msa; name=msa.name, abc=nothing, options...) -> ProfileHMM

Build a profile HMM from a multiple sequence alignment ([`MSA`](@ref)), as `hmmbuild` does. With a
vector of alignments, returns a vector of models.

`name` is the name of the model, required if the alignment has none. The alphabet of a text
alignment is guessed, unless `abc` is given: `AMINO`, `DNA` or `RNA`.

The defaults of the other options are those of `hmmbuild`:
- `columns`: how columns of the alignment become match states. With `:fast`, those where a
  fraction of at least `symfrac=0.5` of the symbols are residues, not gaps; with `:hand`, those
  marked in the reference annotation (`msa.rf`).
- `fragthresh=0.5`: sequences of length up to this fraction of that of the alignment are taken as
  fragments: their terminal gaps are not deletions.
- `weights`: relative weights of the sequences. `:pb` are position-based (Henikoff & Henikoff);
  `:gsc` are from a tree (Gerstein, Sonnhammer & Chothia); `:blosum` are from clusters with
  identity `wid=0.62`; `:none` are uniform.
- `neff`: effective number of sequences. With `:entropy`, that which gives a relative entropy per
  match state of `ere` bits (0.59 for proteins, 0.62 for nucleic acids), more for models so short
  that the total would be below `esigma=45.0`; with `:clusters`, the number of clusters with
  identity `eid=0.62`; with `:none`, the number of sequences. It can also be a number.
- `prior`: `:dirichlet` for a mixture Dirichlet prior, `:laplace` to add 1 to counts, or `:none`.
- `popen`, `pextend`: fixed probabilities of opening and extending a gap.
- `maxinsertlen`: limit to the expected length of insertions.
- `w_length`: for nucleic acids, upper bound on the length of a hit. By default, it is such that
  the model emits longer sequences with probability `w_beta=1e-7`.
- `EmL=200`, `EmN=200`, `EvL=200`, `EvN=200`, `EfL=100`, `EfN=200`: length and number of the
  random sequences used to calibrate the E-values of MSV, Viterbi and Forward scores. `Eft=0.04`
  is the mass of the tail fitted for Forward scores.
- `seed=42`: seeds those random sequences; 0 picks an arbitrary seed.
- `singlemx`: if `true`, make the models of alignments of a single sequence from a score matrix, `mx`
  or `mxfile`, as for a [`Sequence`](@ref). Then `popen` and `pextend` are 0.02 and 0.4 by default or,
  for nucleic acids, 0.03125 and 0.75; for all alignments, as in `hmmbuild`.
"""
function build(msa::MSA; name = msa.name, options...)
    return only(build([isnothing(name) || name == msa.name ? msa : with_fields(msa; name = String(name))]; options...))
end
function build(msas::AbstractVector{MSA}; options...)
    hmms = ProfileHMM[]
    build(r -> push!(hmms, r.hmm), msas; options...)
    return hmms
end

"""
    build(f, msas; threads=Threads.nthreads(), options...)

Call `f(result)` with the [`BuildResult`](@ref) of each alignment in turn. This does not keep all of
them in memory, and `msas` can be any iterator, such as an [`MSAReader`](@ref).
"""
function build(f, msas; threads::Integer = Threads.nthreads(), abc::Union{Alphabet, Nothing} = nothing, options...)
    build_recipe(something(abc, AMINO); options..., singlemx = false) # throws if they are not valid
    threads = max(1, Int(threads))
    settings = Dict{Alphabet, Any}()
    for batch in Iterators.partition(msas, 4 * threads)
        alphabets = [alignment_alphabet(msa, abc) for msa in batch]
        foreach(a -> get!(() -> build_recipe(a; options...), settings, a), alphabets)
        built = parallel_map(collect(zip(batch, alphabets)), threads) do (msa, a)
            build_options, system = settings[a]
            isnothing(system) || nseq(msa) > 1 ? build_with_traces(msa, build_options, a) : build_single(msa, build_options, a, system)
        end
        foreach(f, built)
    end
    return nothing
end
