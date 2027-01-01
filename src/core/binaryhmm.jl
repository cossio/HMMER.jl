# Reading and writing profile HMMs in HMMER's binary format (`.h3m`).

# The formats 3/a to 3/f
const BINARY_HMM_MAGIC = (0xe8ededb6, 0xe8ededb7, 0xe8ededb8, 0xe8ededb9, 0xe8ededb0, 0xe8ededba)

# Flags for the optional data
const HAS_DESC, HAS_RF, HAS_CS = 1 << 1, 1 << 2, 1 << 3
const HAS_EVPARAM, HAS_MAP, HAS_ACC = 1 << 7, 1 << 8, 1 << 9
const HAS_GA, HAS_TC, HAS_NC = 1 << 10, 1 << 11, 1 << 12
const HAS_SURFACE = 1 << 13
const HAS_COMPOSITION, HAS_CHECKSUM, HAS_CONSENSUS, HAS_MM = 1 << 14, 1 << 15, 1 << 16, 1 << 17

const UNSET = -99999f0 # E-value parameters and score thresholds

const ALPHABET_CODES = (RNA, DNA, AMINO)
alphabet_code(abc::Alphabet) = Int32(findfirst(==(abc), ALPHABET_CODES)::Int)
function alphabet_from_code(code::Integer, path)
    checkindex(Bool, 1:length(ALPHABET_CODES), code) || fail("unsupported alphabet in ", path)
    return ALPHABET_CODES[code]
end

"One byte for each node, in HMMER's layout: from node 0, and with a zero at the end."
write_annotation(io::IO, ::Nothing, M::Int) = foreach(_ -> write(io, 0x00), 1:(M + 2))
write_annotation(io::IO, a::Vector{UInt8}, ::Int) = write(io, ' ', a, 0x00)

write_string(io::IO, ::Nothing) = write(io, Int32(0))
write_string(io::IO, s::String) = write(io, Int32(ncodeunits(s) + 1), s, 0x00)

evalue_parameters(hmm::ProfileHMM) = collect(something(hmm.evparam, ntuple(_ -> UNSET, 6)))
"The thresholds GA, TC and NC, of a sequence and a domain each."
score_cutoffs(hmm::ProfileHMM) = [x for c in (hmm.ga, hmm.tc, hmm.nc) for x in something(c, (UNSET, UNSET))]

"""
    write_binary_hmm(io, hmm; version='f')

Write a [`ProfileHMM`](@ref) in HMMER's binary format, or an older version of it, from `'a'`.
"""
function write_binary_hmm(io::IO, hmm::ProfileHMM; version::Char='f')
    flag(x, bit) = isnothing(x) ? 0 : bit
    flags = flag(hmm.desc, HAS_DESC) | flag(hmm.rf, HAS_RF) | flag(hmm.cs, HAS_CS) | flag(hmm.evparam, HAS_EVPARAM) |
        flag(hmm.map, HAS_MAP) | flag(hmm.acc, HAS_ACC) | flag(hmm.ga, HAS_GA) | flag(hmm.tc, HAS_TC) | flag(hmm.nc, HAS_NC) |
        flag(hmm.composition, HAS_COMPOSITION) | flag(hmm.checksum, HAS_CHECKSUM) | flag(hmm.consensus, HAS_CONSENSUS) | flag(hmm.mm, HAS_MM)
    write(io, BINARY_HMM_MAGIC[version - 'a' + 1], Int32(flags), Int32(hmm.M), alphabet_code(hmm.abc))
    write(io, hmm.match[:, 2:end], hmm.insert, hmm.transitions)
    write_string(io, hmm.name)
    isnothing(hmm.acc) || write_string(io, hmm.acc)
    isnothing(hmm.desc) || write_string(io, hmm.desc)
    for annotation in (hmm.rf, hmm.mm, hmm.consensus, hmm.cs)
        isnothing(annotation) || write_annotation(io, annotation, hmm.M)
    end
    write_string(io, hmm.comlog)
    write(io, Int32(hmm.nseq), hmm.eff_nseq)
    version >= 'c' && write(io, Int32(hmm.max_length))
    write_string(io, hmm.date)
    isnothing(hmm.map) || write(io, Int32(0), Int32.(hmm.map))
    ev = evalue_parameters(hmm)
    write(io, something(hmm.checksum, UInt32(0)), version == 'a' ? ev[[2, 1, 5]] : ev, score_cutoffs(hmm))
    isnothing(hmm.composition) || write(io, hmm.composition)
    return nothing
end

"Version of the format, `a` to `f`, of the binary HMM at `pos`; `nothing` if there isn't one."
function binary_hmm_version(bytes::Vector{UInt8}, pos::Int)
    length(bytes) - pos >= 3 || return nothing
    magic = read_value!(ByteCursor(bytes, pos, ""), UInt32)
    i = findfirst(==(magic), BINARY_HMM_MAGIC)
    return isnothing(i) ? nothing : 'a' + (i - 1)
end

"Read the model at the position of `c`, in any of the HMMER3 binary formats."
function read_binary_hmm!(c::ByteCursor)
    version = binary_hmm_version(c.bytes, c.pos)
    isnothing(version) && fail("bad format in binary HMM file ", c.path, ": bad magic number at start of HMM")
    advance!(c, 4)
    flags, M, code = read_value!(c, NTuple{3,Int32})
    abc = alphabet_from_code(code, c.path)
    1 <= M <= length(c.bytes) ÷ (8 * abc.K) || fail("bad format in binary HMM file ", c.path, ": invalid model length ", M)
    has(bit) = flags & bit != 0
    hmm = ProfileHMM(M, abc)
    hmm.match[:, 2:end] = read_values!(c, Matrix{Float32}(undef, abc.K, M))
    hmm.match[1, 1] = 1
    read_values!(c, hmm.insert)
    read_values!(c, hmm.transitions)
    function string!()
        n = Int(read_value!(c, Int32))
        return n == 0 ? nothing : read_string!(c, n - 1)
    end
    annotation!(bit) = has(bit) ? read_values!(c, Vector{UInt8}(undef, M + 2))[2:(M + 1)] : nothing
    hmm.name = something(string!(), "")
    has(HAS_ACC) && (hmm.acc = string!())
    has(HAS_DESC) && (hmm.desc = string!())
    hmm.rf = annotation!(HAS_RF)
    hmm.mm = annotation!(HAS_MM)
    hmm.consensus = annotation!(HAS_CONSENSUS)
    hmm.cs = annotation!(HAS_CS)
    annotation!(HAS_SURFACE)
    hmm.comlog = string!()
    hmm.nseq = read_value!(c, Int32)
    hmm.eff_nseq = read_value!(c, Float32)
    version >= 'c' && (hmm.max_length = read_value!(c, Int32))
    hmm.date = string!()
    has(HAS_MAP) && (hmm.map = read_values!(c, Vector{Int32}(undef, M + 1))[2:end])
    checksum = read_value!(c, UInt32)
    has(HAS_CHECKSUM) && (hmm.checksum = checksum)
    if version >= 'b'
        ev = read_value!(c, NTuple{6,Float32})
    else
        lambda, mu, tau = read_value!(c, NTuple{3,Float32})
        ev = (mu, lambda, mu, lambda, tau, lambda)
    end
    has(HAS_EVPARAM) && (hmm.evparam = ev)
    cutoffs = read_value!(c, NTuple{6,Float32})
    has(HAS_GA) && (hmm.ga = cutoffs[1:2])
    has(HAS_TC) && (hmm.tc = cutoffs[3:4])
    has(HAS_NC) && (hmm.nc = cutoffs[5:6])
    has(HAS_COMPOSITION) && (hmm.composition = read_values!(c, Vector{Float32}(undef, abc.K)))
    version < 'e' && set_consensus!(hmm)
    return hmm
end
