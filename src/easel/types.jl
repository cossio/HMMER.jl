# Sequences and multiple alignments.

"""
    HMMERError(message)

Thrown when an input is unusable, where a HMMER program would print an error and exit.
"""
struct HMMERError <: Exception
    msg::String
end
Base.showerror(io::IO, e::HMMERError) = print(io, "HMMERError: ", e.msg)
fail(msg...) = throw(HMMERError(string(msg...)))

"""
    Sequence

A biological sequence. `residues` holds digital codes when `abc` is an [`Alphabet`](@ref),
and plain text otherwise. Its accession `acc` and its description `desc` are `nothing` when
absent. Convert it to a `String` to get the residues as text.

    Sequence(name, residues; acc=nothing, desc=nothing)

Make a sequence from a string of residues. An empty `acc` or `desc` is the same as `nothing`.
"""
mutable struct Sequence
    name::String
    acc::Union{String, Nothing}
    desc::Union{String, Nothing}
    residues::Vector{UInt8}
    abc::Union{Alphabet, Nothing}
    ss::Union{Vector{UInt8}, Nothing}   # secondary structure annotation, one byte per residue
    taxid::Int
end
Sequence(name, residues::Vector{UInt8}, abc = nothing; acc = nothing, desc = nothing, ss = nothing, taxid = -1) =
    Sequence(name, nonempty(acc), nonempty(desc), residues, abc, ss, taxid)
Sequence(name, seq::AbstractString, abc::Alphabet; kws...) = Sequence(name, digitize(abc, seq), abc; kws...)
Sequence(name, seq::AbstractString; kws...) = Sequence(name, Vector{UInt8}(seq); kws...)

Base.length(sq::Sequence) = length(sq.residues)
Base.String(sq::Sequence) = String(@something maybe(abc -> textize(abc, sq.residues), sq.abc) copy(sq.residues))
function Base.show(io::IO, sq::Sequence)
    return print(io, "Sequence(", repr(sq.name), ", ", length(sq), " residues)")
end

const Annotation = Vector{UInt8}
const OptAnnotation = Union{Annotation, Nothing}

"""
    MSA

A multiple sequence alignment. `rows[i]` is aligned sequence `i`: digital codes when `abc`
is an [`Alphabet`](@ref), and text otherwise. All rows have length `alen`. Optional
annotation that is absent is `nothing`.

    MSA(rows, names; name=nothing)

Make an alignment from strings of equal length.
"""
Base.@kwdef mutable struct MSA
    rows::Vector{Vector{UInt8}}
    names::Vector{String}
    weights::Vector{Float64} = ones(length(rows))
    alen::Int = isempty(rows) ? 0 : length(first(rows))
    abc::Union{Alphabet, Nothing} = nothing
    has_weights::Bool = false              # weights were given in the file (or computed)
    name::Union{String, Nothing} = nothing
    desc::Union{String, Nothing} = nothing
    acc::Union{String, Nothing} = nothing
    author::Union{String, Nothing} = nothing
    # per-column annotation
    ss_cons::OptAnnotation = nothing
    sa_cons::OptAnnotation = nothing
    pp_cons::OptAnnotation = nothing
    rf::OptAnnotation = nothing
    mm::OptAnnotation = nothing
    # per-sequence annotation; `nothing`, or one entry per sequence
    sqacc::Union{Vector{Union{String, Nothing}}, Nothing} = nothing
    sqdesc::Union{Vector{Union{String, Nothing}}, Nothing} = nothing
    ss::Union{Vector{OptAnnotation}, Nothing} = nothing
    sa::Union{Vector{OptAnnotation}, Nothing} = nothing
    pp::Union{Vector{OptAnnotation}, Nothing} = nothing
    # Pfam cutoffs, in the order TC1 TC2 GA1 GA2 NC1 NC2
    cutoffs::Vector{Union{Float32, Nothing}} = fill(nothing, 6)
    # everything else in a Stockholm file, in order of appearance
    comments::Vector{String} = []
    gf::Vector{Pair{String, String}} = []
    gs::Vector{Pair{String, Vector{Union{String, Nothing}}}} = []
    gc::Vector{Pair{String, Annotation}} = []
    gr::Vector{Pair{String, Vector{OptAnnotation}}} = []
end

function MSA(rows::Vector{Vector{UInt8}}, names::Vector{String}, abc = nothing)
    allequal(length, rows) || throw(ArgumentError("aligned sequences differ in length"))
    return MSA(; rows, names, abc)
end

function MSA(rows::AbstractVector{<:AbstractString}, names::AbstractVector{<:AbstractString}; name = nothing)
    length(rows) == length(names) || throw(ArgumentError("need one name for each sequence"))
    msa = MSA(Vector{UInt8}[Vector{UInt8}(row) for row in rows], collect(String, names))
    msa.name = name
    return msa
end

nseq(msa::MSA) = length(msa.rows)
function Base.show(io::IO, msa::MSA)
    return print(io, "MSA(", nseq(msa), " sequences, ", msa.alen, " columns)")
end

"Digitize a text-mode alignment in place."
function digitize!(msa::MSA, abc::Alphabet)
    msa.abc === abc && return msa
    isnothing(msa.abc) || throw(ArgumentError("alignment is already digital"))
    for i in eachindex(msa.rows)
        msa.rows[i] = digitize(abc, msa.rows[i], msa.names[i])
    end
    msa.abc = abc
    return msa
end

function count_letters!(ct::Vector{Int}, row, n::Int, limit::Int)
    for c in row
        u = c & 0xdf
        if UInt8('A') <= u <= UInt8('Z') && c >= UInt8('A')
            ct[u - UInt8('A') + 1] += 1
            n += 1
            n > limit && break
        end
    end
    return n
end

"Guess the alphabet of an alignment as Easel does; `nothing` if undecidable."
function guess_alphabet(msa::MSA)
    isnothing(msa.abc) || return msa.abc
    ct = zeros(Int, 26)
    amino = dna = rna = 0
    for row in msa.rows
        fill!(ct, 0)
        count_letters!(ct, row, 0, 10000)
        abc = guess_alphabet(ct)
        amino += abc === AMINO
        dna += abc === DNA
        rna += abc === RNA
    end
    amino > 0 && dna + rna == 0 && return AMINO
    amino == 0 && dna > 0 && return DNA
    amino == 0 && rna > 0 && return RNA
    fill!(ct, 0)
    n = 0
    for row in msa.rows
        n = count_letters!(ct, row, n, 10000)
        n > 10000 && break
    end
    return guess_alphabet(ct)
end
