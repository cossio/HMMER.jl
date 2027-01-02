# Databases of models prepared for scanning with sequences: the files that `hmmpress` makes,
# which are interchangeable with those of the original program.
#
# - `.h3m` has the models in HMMER's binary format, and `.h3i` is an index of it;
# - `.h3f` has what the MSV filter needs, for each model in turn;
# - `.h3p` has the rest of the search profiles.
#
# They have vectors of 16 bytes, as this is the width that the original uses.

const PRESSED_SUFFIXES = (".h3m", ".h3i", ".h3f", ".h3p")
const MSV_MAGIC, PROFILE_MAGIC = 0xb3e6e6f3, 0xb3e6f0f3
const PRESSED_LANES = 16
const EXTRA_SSV_VECTORS = 17        # copies of the first ones, after the last
const PRESSED_LENGTH = 400          # length of sequences that profiles are set up for

"A model in the formats of the files `.h3m`, `.h3f` and `.h3p`. Offsets in these files are left out."
struct PressedRecord
    name::String
    acc::Union{String, Nothing}
    hmm::Vector{UInt8}
    msv::Vector{UInt8}
    profile::Vector{UInt8}
end

function PressedRecord(hmm::ProfileHMM, bg::Background)
    isempty(hmm.name) && fail("Every HMM must have a name to be indexed")
    core = sprint(write_binary_hmm, hmm)
    hmm = with_defaults(hmm)
    lo = LogOdds(hmm, bg)
    return PressedRecord(hmm.name, hmm.acc, codeunits(core), take!(msv_record(hmm, lo)), take!(profile_record(hmm, lo)))
end

const NO_OFFSETS = zeros(Int64, 3)
"Where the offsets are in a record of the MSV filter, from its end: there are 20 numbers and a sentinel after them."
const OFFSETS_FROM_END = 24 + 20 * 4 + 4

function msv_record(hmm::ProfileHMM, lo::LogOdds)
    io = IOBuffer()
    M, Kp = hmm.M, hmm.abc.Kp
    bias, tbm, tec, rb = byte_scores(lo)
    write(io, MSV_MAGIC, Int32(M), alphabet_code(hmm.abc), Int32(ncodeunits(hmm.name)), hmm.name, 0x00)
    write(io, Int32(hmm.max_length), UInt8(tbm), UInt8(tec), UInt8(LengthModel(PRESSED_LENGTH).tjb_b), SCALE_B, UInt8(BASE_B), UInt8(bias))
    costs = reshape(stripe(rb, PRESSED_LANES, 0xff), PRESSED_LANES, :, Kp)
    signed = signed_cost.(costs, bias)
    Q = size(costs, 2)
    write(io, signed[:, mod1.(1:(Q + EXTRA_SSV_VECTORS), Q), :], costs)
    write(io, evalue_parameters(hmm), NO_OFFSETS)
    composition = zeros(Float32, 20)
    composition[1:(hmm.abc.K)] = hmm.composition::Vector{Float32}
    write(io, composition, MSV_MAGIC)
    return io
end

function profile_record(hmm::ProfileHMM, lo::LogOdds)
    io = IOBuffer()
    M = hmm.M
    write(io, PROFILE_MAGIC, Int32(M), alphabet_code(hmm.abc), Int32(ncodeunits(hmm.name)), hmm.name, 0x00)
    for s in (hmm.acc, hmm.desc) # without the zero at the end if absent
        isnothing(s) ? write(io, Int32(0)) : write(io, Int32(ncodeunits(s)), s, 0x00)
    end
    foreach(a -> write_annotation(io, a, M), (hmm.rf, hmm.mm, hmm.cs, hmm.consensus))

    lm = LengthModel(PRESSED_LENGTH)
    emissions, transitions, ddbound = viterbi_tables(lo, PRESSED_LANES ÷ 2)
    write(io, transitions, emissions)
    e, move = word(log32(lm.e_move)), Int16(lm.move_w)
    write(io, e, word(log32(lm.e_loop))) # to C and J
    foreach(_ -> write(io, move, Int16(0)), (:N, :J, :C))
    write(io, SCALE_W, Int16(BASE_W), Int16(ddbound), 0.0f0)

    emissions, transitions = forward_tables(lo)
    write(io, transitions, emissions)
    write(io, lm.e_move, lm.e_loop)
    foreach(_ -> write(io, exp32(log32(lm.move)), exp32(log32(lm.loop))), (:N, :J, :C))

    write(io, score_cutoffs(hmm), 1.0f0, Int32(1), Int32(PRESSED_LENGTH), PROFILE_MAGIC) # 1: multihit local alignment
    return io
end

"""
    press(hmms, path) -> (; models, accessions)

Write `hmms`, which can be any iterator, as a pressed database: the files `path.h3m`,
`path.h3i`, `path.h3f` and `path.h3p`. Replaces them if they exist. Returns how many names and
accessions there are in the index.
"""
function press(hmms, path::AbstractString)
    paths = map(suffix -> path * suffix, PRESSED_SUFFIXES)
    records = IndexedRecord[]
    aliases = Pair{String, String}[]
    first_abc = nothing
    files = IOStream[]
    try
        foreach(p -> push!(files, open(p, "w")), paths)
        hmmfile, index, msvfile, profilefile = files
        for batch in Iterators.partition(hmms, 64)
            abc = @something first_abc first(batch).abc
            first_abc = abc
            all(hmm -> hmm.abc === abc, batch) || fail("HMM file ", path, " contains different alphabets")
            bg = Background(abc)
            for r in parallel_map(hmm -> PressedRecord(hmm, bg), batch, Threads.nthreads())
                offsets = Int64[position(hmmfile), position(msvfile), position(profilefile)]
                push!(records, IndexedRecord(r.name, 1, offsets[1]))
                isnothing(r.acc) || push!(aliases, r.acc => r.name)
                write(hmmfile, r.hmm)
                n = length(r.msv) - OFFSETS_FROM_END
                write(msvfile, view(r.msv, 1:n), offsets, view(r.msv, (n + 1 + sizeof(offsets)):length(r.msv)))
                write(profilefile, r.profile)
            end
        end
        isempty(records) && fail("no HMM found in ", path)
        write_ssi(index, [String(path)], records, aliases)
        foreach(close, files)
    catch # do not leave partial files
        foreach(close, files)
        foreach(p -> rm(p; force = true), paths[1:length(files)])
        rethrow()
    end
    return (; models = length(records), accessions = length(aliases))
end

ispressed(path::AbstractString) = all(suffix -> isfile(path * suffix), PRESSED_SUFFIXES)

"""
    PressedDatabase(path)

The models that `hmmpress` prepared from the HMM file `path`. The files are mapped to memory.
"""
struct PressedDatabase
    path::String
    abc::Alphabet
    hmms::Vector{UInt8}
    msv::Vector{UInt8}
    profiles::Vector{UInt8}
    lengths::Vector{Int}        # of the models
    offsets::Vector{Int}        # in `msv`, of the data of the MSV filter, for each model
end
Base.length(db::PressedDatabase) = length(db.offsets)

function PressedDatabase(path::AbstractString)
    ispressed(path) || fail("Failed to open binary auxfiles for ", path, ": use hmmpress first")
    hmms, msv, profiles = map(suffix -> Mmap.mmap(path * suffix, Vector{UInt8}), (".h3m", ".h3f", ".h3p"))
    abc = nothing
    lengths, offsets = Int[], Int[]
    msvpath = path * ".h3f"
    read_binary(msv, 1, msvpath) do io
        while !eof(io)
            M, code, n = read_header(io, MSV_MAGIC, msvpath)
            this = alphabet_from_code(code, msvpath)
            isnothing(abc) && (abc = this)
            abc === this || fail("HMM file ", path, " contains different alphabets")
            read_string(io, n, msvpath)
            skip(io, 4) # `max_length`
            push!(lengths, M)
            push!(offsets, position(io) + 1)
            Q = nsegments(M, PRESSED_LANES)
            skip(io, MSV_HEADER_SIZE + PRESSED_LANES * this.Kp * (2Q + EXTRA_SSV_VECTORS) + MSV_FOOTER_SIZE)
            read(io, UInt32) == MSV_MAGIC || fail("bad sentinel magic; ", msvpath, " file corrupted?")
        end
    end
    isnothing(abc) && fail("bad format, binary auxfiles, ", path, ": no models")
    return PressedDatabase(path, abc, hmms, msv, profiles, lengths, offsets)
end

# From B->M costs to the bias; and from E-value parameters to the composition
const MSV_HEADER_SIZE = 3 + 4 + 2
const MSV_FOOTER_SIZE = 6 * 4 + 24 + 20 * 4

"Check the magic number of a record; returns the length of the model, its alphabet, and the length of its name."
function read_header(io::IO, expected::UInt32, path::AbstractString)
    magic = read(io, UInt32)
    if magic != expected
        # the upper half is the version, here those from 3/a to 3/e
        magic % UInt16 == expected % UInt16 && magic >> 16 in (0xe8b3, 0xb3e2, 0xb3e3, 0xb3e4, 0xb3e5) ||
            fail("bad format, binary auxfiles, ", path, ": bad magic; not an HMM database?")
        fail("bad format, binary auxfiles, ", path, ": they are in an outdated HMMER format; please hmmpress your HMM file again")
    end
    M, code, n = read_numbers(io, Int32, 3)
    M > 0 || fail("bad format, binary auxfiles, ", path, ": invalid model length ", M)
    return Int(M), code, Int(n)
end

"""
The data of a model in a [`PressedDatabase`](@ref) that its MSV filter needs. The database must
be preserved from garbage collection while this is in use.
"""
struct PressedModel
    M::Int
    tbm_b::Int
    tec_b::Int
    bias_b::Int
    ssv_scores::Ptr{Int8}
    msv_scores::Ptr{UInt8}
    evparam::NTuple{6, Float32}
    offsets::NTuple{3, Int64}    # in the files `.h3m`, `.h3f` and `.h3p`
    composition::Ptr{Float32}
end

function PressedModel(db::PressedDatabase, i::Int)
    M = db.lengths[i]
    Q, Kp = nsegments(M, PRESSED_LANES), db.abc.Kp
    header = pointer(db.msv, db.offsets[i])
    ssv = header + MSV_HEADER_SIZE
    msv = ssv + PRESSED_LANES * Kp * (Q + EXTRA_SSV_VECTORS)
    footer = msv + PRESSED_LANES * Kp * Q
    return PressedModel(
        M, unsafe_load(header), unsafe_load(header, 2), unsafe_load(header, MSV_HEADER_SIZE), Ptr{Int8}(ssv), msv,
        unsafe_load(Ptr{NTuple{6, Float32}}(footer)), unsafe_load(Ptr{NTuple{3, Int64}}(footer + 24)), Ptr{Float32}(footer + 48),
    )
end

"The maximum length of hits of a nucleic model, which goes before the data of its MSV filter."
max_length(db::PressedDatabase, i::Int) = GC.@preserve db Int(unsafe_load(Ptr{Int32}(pointer(db.msv, db.offsets[i] - 4))))

"The whole model, from the file `.h3m`."
read_model(db::PressedDatabase, i::Int) = GC.@preserve db read_model(db, PressedModel(db, i))
function read_model(db::PressedDatabase, m::PressedModel)
    path = db.path * ".h3m"
    return with_defaults(read_binary(io -> read_binary_hmm(io, path), db.hmms, m.offsets[1] + 1, path))
end

"Everything about a model that searches need after the MSV filter."
function SearchProfile(db::PressedDatabase, m::PressedModel)
    path = db.path * ".h3p"
    return read_binary(io -> SearchProfile(io, path, db, m), db.profiles, m.offsets[3] + 1, path)
end

function SearchProfile(io::IO, path::AbstractString, db::PressedDatabase, m::PressedModel)
    M, abc = m.M, db.abc
    hmm = read_model(db, m)
    length_, _, n = read_header(io, PROFILE_MAGIC, path)
    read_string(io, n, path) == hmm.name && M == length_ == hmm.M && hmm.abc === abc ||
        fail("bad format, binary auxfiles, ", db.path, ": files have different models")
    for _ in (:acc, :desc)
        n = read(io, Int32)
        n > 0 && read_string(io, n, path)
    end
    skip(io, 4 * (M + 2)) # annotation, which is in `hmm` too
    W = PRESSED_LANES ÷ 2
    Q = nsegments(M, W)
    vit_transitions = read!(io, Vector{Int16}(undef, 8W * Q))
    vit_scores = read!(io, Vector{Int16}(undef, W * Q * abc.Kp))
    skip(io, 16 + 4 + 2) # special states and units
    ddbound_w = Int(read(io, Int16))
    skip(io, 4)
    Q = nsegments(M, 4)
    fwd_transitions = read!(io, Vector{Float32}(undef, 32Q))
    fwd_odds = read!(io, Vector{Float32}(undef, 4Q * abc.Kp))
    skip(io, 4 * (8 + 6 + 3))
    read(io, UInt32) == PROFILE_MAGIC || fail("bad sentinel magic; ", path, " file corrupted?")
    return SearchProfile(;
        hmm, m.evparam, m.bias_b, m.tbm_b, m.tec_b,
        vit_scores = restripe_emissions(vit_scores, M), vit_transitions = restripe_transitions(vit_transitions, M),
        ddbound_w, fwd_odds, fwd_transitions,
    )
end

# The tables of the Viterbi filter in `WORD_LANES` lanes, from those in half of `PRESSED_LANES`.

restripe_emissions(x::Vector{Int16}, M::Int) = restripe(x, M, length(x) ÷ (nsegments(M, PRESSED_LANES ÷ 2) * PRESSED_LANES ÷ 2), 1)
function restripe_transitions(x::Vector{Int16}, M::Int)
    n = length(x) ÷ 8 # the last eighth has the D->D transitions, separately
    return vcat(restripe(x[1:(7n)], M, 1, 7), restripe(x[(7n + 1):end], M, 1, 1))
end

"The costs of the MSV filter in `BYTE_LANES` lanes, from those in `PRESSED_LANES`."
restripe_costs(x::Vector{UInt8}, M::Int, Kp::Int) = restripe(x, M, Kp, 1, PRESSED_LANES, BYTE_LANES, 0xff)

"`x` consists of `ntables` tables, each with `stride` vectors for each segment."
restripe(x::Vector{Int16}, M::Int, ntables::Int, stride::Int) = restripe(x, M, ntables, stride, PRESSED_LANES ÷ 2, WORD_LANES, typemin(Int16))
function restripe(x::Vector{T}, M::Int, ntables::Int, stride::Int, V::Int, W::Int, padding::T) where {T}
    V == W && return x
    P, Q = nsegments(M, V), nsegments(M, W)
    from = reshape(x, V, stride, P, ntables)
    to = fill(padding, W, stride, Q, ntables)
    @inbounds for t in 1:ntables
        p, v, q, w = 1, 1, 1, 1 # where the scores of a node are
        for _ in 1:M
            for s in 1:stride
                to[w, s, q, t] = from[v, s, p, t]
            end
            p == P ? (p = 1; v += 1) : (p += 1)
            q == Q ? (q = 1; w += 1) : (q += 1)
        end
    end
    return vec(to)
end

# --- The SSV filter on pressed models -------------------------------------------------
#
# Vector q of the scores of a residue has nodes z * Q + q + 1 for lanes z. A register follows
# one diagonal for each lane, so it has to read the next vector for each residue; and when it
# gets past the last one, its lanes are shifted by one and it starts again from the first.
# The copies of the first vectors after the last allow several registers to read at a common
# position. This is the algorithm of HMMER, but with two of its registers in each of ours.

const VecP = Vec{2PRESSED_LANES, Int8}
const SSV_PAIRS = 9 # registers used at once; limited by the copies of the first vectors

"Shift the lower (0) or upper (1) half of `v` up by one lane, which becomes the lowest score."
@generated function shift_half(v::VecP, ::Val{H}) where {H}
    W = PRESSED_LANES
    idx = Tuple(i ÷ W != H ? i : i % W == 0 ? 2W : i - 1 for i in 0:(2W - 1))
    return :(shufflevector(v, VecP(Int8(-128)), Val{$idx}()))
end

"""
The best score of the diagonals that start at vectors `first` to `first + 2B - 1`, of `Q`, or
`best` if it is better. `2B` can be up to `Q`; or `Q + 1`, and then `first` must be 0.
"""
@generated function ssv_diagonals(scores::Ptr{Int8}, stride::Int, Q::Int, dsq::Ptr{UInt8}, L::Int, first::Int, best::Vec{2PRESSED_LANES, UInt8}, ::Val{B}) where {B}
    W = PRESSED_LANES
    step = quote # score residue i + 1 with the first diagonal at vector q
        row = scores + Int(unsafe_load(dsq, i + 1)) * stride + q * $W
        @nexprs $B j -> begin
            s_j = sub_saturate(s_j, vload(VecP, row + 2 * $W * (j - 1)))
            best = max(best, reinterpret(Vec{2 * $W, UInt8}, s_j))
        end
        i += 1
        q += 1
    end
    shift(d) = (s = Symbol(:s_, d ÷ 2 + 1); :($s = shift_half($s, Val($(d % 2)))))
    # diagonals reach the end in turn, from the last one
    wrap(d) = quote
        i < L || return best
        $(shift(d))
        $(d == 0 ? :(q = 0) : nothing)
        $step
    end
    # if there are Q + 1, the first and the last are the same and reach the end together
    wrap_all = quote
        while true
            i < L || return best
            $(shift(2B - 1))
            $(shift(0))
            q = 0
            $step
            $([wrap(d) for d in (2B - 2):-1:1]...)
        end
    end
    return quote
        $(Expr(:meta, :noinline))
        @nexprs $B j -> (s_j = VecP(Int8(-128)))
        i, q = 0, first
        2 * $B > Q && $wrap_all
        while true
            for _ in 1:min(L - i, Q - 2 * $B + 1 - q)
                $step
            end
            $([wrap(d) for d in (2B - 1):-1:0]...)
        end
    end
end

@generated function ssv_diagonals(scores, stride, Q, dsq, L, first, best, npairs::Int)
    ex = :best
    for k in 1:SSV_PAIRS
        ex = :(npairs == $k ? ssv_diagonals(scores, stride, Q, dsq, L, first, best, Val($k)) : $ex)
    end
    return ex
end

function ssv_best(m::PressedModel, dsq::Ptr{UInt8}, L::Int)
    Q = nsegments(m.M, PRESSED_LANES)
    stride = PRESSED_LANES * (Q + EXTRA_SSV_VECTORS)
    best = Vec{2PRESSED_LANES, UInt8}(0x80)
    left = (Q + 1) ÷ 2 # pairs of diagonals
    nblocks = (left - 1) ÷ SSV_PAIRS + 1
    from = 0
    for b in nblocks:-1:1
        n = (left - 1) ÷ b + 1
        # if Q is odd, the last pair has a diagonal of the one before
        best = ssv_diagonals(m.ssv_scores, stride, Q, dsq, L, nblocks == 1 ? 0 : min(from, Q - 2n), best, n)
        from += 2n
        left -= n
    end
    return Int(maximum(best))
end

msv_table(m::PressedModel) = Ptr{Vec{PRESSED_LANES, UInt8}}(m.msv_scores)
