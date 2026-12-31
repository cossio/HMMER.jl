# Building a profile HMM from a multiple alignment.

# Target mean relative entropy per match state, in bits, that sets the effective number of
# sequences; raised for short models so that their total information is at least `esigma`.
const RE_TARGET_AMINO = 0.59
const RE_TARGET_NUCLEIC = 0.62
const ESIGMA = 45.0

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

"Turn the terminal gaps of sequences no longer than half the alignment into missing data."
function mark_fragments!(msa::MSA, threshold=0.5)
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

"Columns in which at least half of the weighted symbols are residues."
function assign_match_columns(msa::MSA, symfrac::Float32=0.5f0)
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
function effective_sequence_number(hmm::ProfileHMM, bg::Background, prior::Prior)
    M = hmm.M
    target = (ESIGMA - LOG2R * log(2.0 / (Float64(M) * Float64(M + 1)))) / M
    target = max(isnucleic(hmm.abc) ? RE_TARGET_NUCLEIC : RE_TARGET_AMINO, target)
    counts = zeros(Float32, hmm.abc.K)
    c = Float64[]
    p = Float64[]
    function excess(neff) # only match emissions matter for the relative entropy
        scale = Float32(neff / hmm.nseq)
        kl = 0.0
        for k in 2:(M + 1)
            counts .= view(hmm.match, :, k) .* scale
            estimate!(counts, prior.match, c, p)
            kl += relative_entropy(counts, bg.f)
        end
        return kl / M - target
    end
    return excess(Float64(hmm.nseq)) > 0 ? bisect(excess, 0.0, Float64(hmm.nseq), 0.01) : Float64(hmm.nseq)
end

struct BuildResult
    hmm::ProfileHMM
    msa::MSA                    # with fragments marked and residues masked
    traces::Vector{Trace}
end

function build_with_traces(input::MSA, name, seed)
    nseq(input) >= 1 || fail("the alignment has no sequences")
    abc = guess_alphabet(input)
    isnothing(abc) && fail("couldn't guess the alphabet of the alignment")
    msa = digitize!(copy_for_editing(input), abc)
    isnothing(name) || (msa.name = String(name))
    isnothing(msa.name) && fail("unable to name the HMM: the alignment has no name")
    check_missing_data(msa)
    chksum = checksum(msa)
    bg = Background(abc)
    prior = prior_for(abc)

    position_based_weights!(msa)
    mark_fragments!(msa)
    ismatch = assign_match_columns(msa)
    M = count(ismatch)
    M == 0 && fail("Alignment ", msa.name, " has no consensus columns w/ > 50% residues - can't build a model.")
    apply_model_mask!(msa)
    hmm = ProfileHMM(M, abc)
    traces = [trace_from_alignment(row, ismatch, abc) for row in msa.rows]
    for (row, w, tr) in zip(msa.rows, msa.weights, traces)
        count_trace!(hmm, row, Float32(w), tr)
    end
    hmm.nseq = nseq(msa)

    cols = findall(ismatch)
    pick(a) = isnothing(a) ? nothing : a[cols]
    hmm.map = cols
    hmm.rf = pick(msa.rf)
    hmm.mm = isnothing(msa.mm) ? nothing : replace(msa.mm[cols], UInt8('.') => UInt8('-'))
    hmm.cs = pick(msa.ss_cons)
    !isnothing(hmm.rf) && UInt8(' ') in hmm.rf && fail("input alignment contains an RF line with spaces")

    hmm.eff_nseq = effective_sequence_number(hmm, bg, prior)
    scale = Float32(Float64(hmm.eff_nseq) / hmm.nseq)
    hmm.transitions .*= scale
    hmm.match .*= scale
    hmm.insert .*= scale
    estimate_parameters!(hmm, prior)

    clean(s) = isnothing(s) ? nothing : String(rstrip(s))
    hmm.name = clean(msa.name)
    hmm.acc = clean(msa.acc)
    hmm.desc = clean(msa.desc)
    hmm.date = c_time()
    set_composition!(hmm)
    set_consensus!(hmm)
    tc1, tc2, ga1, ga2, nc1, nc2 = msa.cutoffs
    cutoff(a, b) = isnothing(a) ? nothing : (a, something(b, -99999f0))
    hmm.ga = cutoff(ga1, ga2)
    hmm.tc = cutoff(tc1, tc2)
    hmm.nc = cutoff(nc1, nc2)

    calibrate!(hmm, bg; seed)
    if !isnothing(hmm.mm)
        for k in 1:(M - 1)
            hmm.mm[k] == UInt8('m') && (hmm.match[:, k + 1] .= bg.f)
        end
    end
    isnucleic(abc) && (hmm.max_length = maximum_length(hmm))
    hmm.checksum = chksum
    return BuildResult(hmm, msa, traces)
end

function copy_for_editing(msa::MSA)
    fields = Any[getfield(msa, f) for f in fieldnames(MSA)]
    new = MSA(fields...)
    new.rows = copy.(msa.rows)
    new.weights = copy(msa.weights)
    return new
end

"The current time in the format of C's `ctime`."
function c_time(t::DateTime=now())
    return string(
        dayabbr(t), ' ', monthabbr(t), ' ', lpad(day(t), 2), ' ', Dates.format(t, "HH:MM:SS"), ' ', year(t),
    )
end

"""
    build(msa; name=msa.name, abc=nothing, seed=42) -> ProfileHMM

Build a profile HMM from a multiple sequence alignment ([`MSA`](@ref)), as `hmmbuild` does
with its default options.

`name` is the name of the model, required if the alignment has none. The alphabet of a text
alignment is guessed, unless `abc` is given: `AMINO`, `DNA` or `RNA`. `seed` seeds the random
sequences used to calibrate E-values; 0 picks an arbitrary seed.
"""
function build(msa::MSA; name=msa.name, abc::Union{Alphabet,Nothing}=nothing, seed::Integer=42)
    isnothing(abc) || msa.abc === abc || (msa = digitize!(copy_for_editing(msa), abc))
    return build_with_traces(msa, name, seed).hmm
end
