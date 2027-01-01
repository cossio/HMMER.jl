# Digital biosequence alphabets (Easel's `esl_alphabet`).
#
# Digital residue codes are stored 0-based, exactly as in Easel: `0:K-1` are the canonical
# residues, `K` is the gap, `K+1:Kp-3` are degeneracies (`Kp-3` is the fully degenerate
# "unknown"), `Kp-2` is the nonresidue `*`, and `Kp-1` is missing data `~`.

const DSQ_ILLEGAL = 0xfe
const DSQ_IGNORED = 0xfd

"""
    Alphabet

A digital biosequence alphabet. Use one of the constants `AMINO`, `DNA` or `RNA`.
"""
struct Alphabet
    type::Symbol                 # :amino, :DNA or :RNA
    K::Int                       # number of canonical residues
    Kp::Int                      # total number of symbols
    sym::Vector{UInt8}           # symbol of digital code x is sym[x + 1]
    inmap::Vector{UInt8}         # digital code of byte c is inmap[c + 1]
    degen::Matrix{Bool}          # degen[y + 1, x + 1]: code x may represent canonical residue y
    ndegen::Vector{Int}
    complement::Vector{UInt8}    # empty unless nucleic
end

function Alphabet(type::Symbol, symbols::String, K::Int, equiv, degeneracies, complement = UInt8[])
    sym = Vector{UInt8}(symbols)
    Kp = length(sym)
    inmap = fill(DSQ_ILLEGAL, 256)
    for (i, c) in enumerate(sym)
        inmap[c + 1] = i - 1
    end
    for (from, to) in equiv
        inmap[UInt8(from) + 1] = inmap[UInt8(to) + 1]
    end
    for uc in 'A':'Z' # case-insensitive
        inmap[UInt8(lowercase(uc)) + 1] = inmap[UInt8(uc) + 1]
    end
    degen = zeros(Bool, K, Kp)
    for x in 1:K
        degen[x, x] = true
    end
    degen[:, Kp - 2] .= true
    for (c, residues) in degeneracies, r in residues
        degen[inmap[UInt8(r) + 1] + 1, inmap[UInt8(c) + 1] + 1] = true
    end
    return Alphabet(type, K, Kp, sym, inmap, degen, vec(sum(degen; dims = 1)), complement)
end

const NUCLEIC_COMPLEMENT = UInt8[3, 2, 1, 0, 4, 6, 5, 8, 7, 9, 10, 14, 13, 12, 11, 15, 16, 17]

const AMINO = Alphabet(
    :amino, "ACDEFGHIKLMNPQRSTVWY-BJZOUX*~", 20,
    ['_' => '-', '.' => '-'],
    ['B' => "ND", 'J' => "IL", 'Z' => "QE", 'U' => "C", 'O' => "K"],
)

const DNA = Alphabet(
    :DNA, "ACGT-RYMKSWHBVDN*~", 4,
    ['U' => 'T', 'X' => 'N', 'I' => 'A', '_' => '-', '.' => '-'],
    [
        'R' => "AG", 'Y' => "CT", 'M' => "AC", 'K' => "GT", 'S' => "CG", 'W' => "AT",
        'H' => "ACT", 'B' => "CGT", 'V' => "ACG", 'D' => "AGT",
    ],
    NUCLEIC_COMPLEMENT,
)

const RNA = Alphabet(
    :RNA, "ACGU-RYMKSWHBVDN*~", 4,
    ['T' => 'U', 'X' => 'N', 'I' => 'A', '_' => '-', '.' => '-'],
    [
        'R' => "AG", 'Y' => "CU", 'M' => "AC", 'K' => "GU", 'S' => "CG", 'W' => "AU",
        'H' => "ACU", 'B' => "CGU", 'V' => "ACG", 'D' => "AGU",
    ],
    NUCLEIC_COMPLEMENT,
)

Base.show(io::IO, abc::Alphabet) = print(io, "HMMER.", abc.type === :amino ? "AMINO" : abc.type)

isnucleic(abc::Alphabet) = !isempty(abc.complement)

function alphabet_from_name(name::AbstractString)
    lc = lowercase(name)
    lc == "amino" && return AMINO
    lc == "dna" && return DNA
    lc == "rna" && return RNA
    return nothing
end

# All predicates take 0-based digital codes.
iscanonical(abc::Alphabet, x::Integer) = x < abc.K
isgap(abc::Alphabet, x::Integer) = x == abc.K
isdegenerate(abc::Alphabet, x::Integer) = abc.K < x < abc.Kp - 2
isresidue(abc::Alphabet, x::Integer) = x < abc.K || isdegenerate(abc, x)
isunknown(abc::Alphabet, x::Integer) = x == abc.Kp - 3
isnonresidue(abc::Alphabet, x::Integer) = x == abc.Kp - 2
ismissingdata(abc::Alphabet, x::Integer) = x == abc.Kp - 1
gapcode(abc::Alphabet) = UInt8(abc.K)
unknowncode(abc::Alphabet) = UInt8(abc.Kp - 3)
missingcode(abc::Alphabet) = UInt8(abc.Kp - 1)
symbol(abc::Alphabet, x::Integer) = @inbounds abc.sym[x + 1]

"Digitize the text of a sequence called `name`."
function digitize(abc::Alphabet, seq, name = "sequence")
    bytes = seq isa AbstractString ? codeunits(seq) : seq
    dsq = Vector{UInt8}(undef, length(bytes))
    for (i, c) in enumerate(bytes)
        x = abc.inmap[c + 1]
        x < abc.Kp || fail(name, ": invalid character ", repr(Char(c)), " at position ", i)
        dsq[i] = x
    end
    return dsq
end

"Convert a digital sequence to a vector of (upper-case) symbols."
textize(abc::Alphabet, dsq::AbstractVector{UInt8}) = UInt8[symbol(abc, x) for x in dsq]

"Guess the alphabet from counts of the letters A-Z; `nothing` if undecidable."
function guess_alphabet(ct::AbstractVector{<:Integer})
    count(c) = ct[c - 'A' + 1]
    tally(cs) = (sum(count, cs), Base.count(c -> count(c) > 0, cs))
    n = sum(ct)
    n1, x1 = tally("EFIJLOPQZ")
    n2, x2 = tally("ACG")
    n3, x3 = tally("DHKMRSVWY")
    nt, nu, nx, nn = count('T'), count('U'), count('X'), count('N')
    xt, xu, xn = nt > 0, nu > 0, nn > 0
    n <= 10 && return nothing
    n > 2000 && nn == n && return DNA
    n1 > 0 && return AMINO
    n - (n2 + nt + nn) <= 0.02n && x2 + xt == 4 && return DNA
    n - (n2 + nu + nn) <= 0.02n && x2 + xu == 4 && return RNA
    n - (n1 + n2 + n3 + nn + nt + nx) <= 0.02n && n3 > n2 && x1 + x2 + x3 + xn + xt >= 15 && return AMINO
    return nothing
end

"Add weight `wt` for residue `x` to the counts `ct`, spreading degeneracies evenly."
function count_residue!(ct::AbstractVector{T}, abc::Alphabet, x::Integer, wt::T) where {T}
    if x <= abc.K
        ct[x + 1] += wt
    elseif x < abc.Kp - 2
        for y in 1:abc.K
            abc.degen[y, x + 1] && (ct[y] += wt / T(abc.ndegen[x + 1]))
        end
    end
    return ct
end

"Set scores of degenerate residues to the `p`-weighted expectation of the canonical scores."
function expect_scores!(sc::AbstractVector{Float32}, abc::Alphabet, p::AbstractVector{Float32})
    for x in (abc.K + 1):(abc.Kp - 3)
        result = 0.0f0
        denom = 0.0f0
        for i in 1:abc.K
            if abc.degen[i, x + 1]
                result += sc[i] * p[i]
                denom += p[i]
            end
        end
        sc[x + 1] = result / denom
    end
    return sc
end

"Set odds ratios of degenerate residues to the unweighted average over the canonical ones."
function average_scores!(sc::AbstractVector{Float32}, abc::Alphabet)
    for x in (abc.K + 1):(abc.Kp - 3)
        result = 0.0f0
        for i in 1:abc.K
            abc.degen[i, x + 1] && (result += sc[i])
        end
        sc[x + 1] = result / Float32(abc.ndegen[x + 1])
    end
    return sc
end
