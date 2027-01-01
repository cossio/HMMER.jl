# FM-indexes of DNA databases, in the file format of makehmmerdb.
#
# A database is a series of blocks. The text of each one is the concatenation of sequences, or
# segments of them, and ends with a `$`. There are two indexes of it: one of the reversed text,
# to search for strings that grow to the right, and one of the text, to do so on both sides.

const BLOCK_SEQUENCES = 100_000     # maximum in a block
const BLOCK_OVERLAP = 20_000        # residues of a sequence that are in two consecutive blocks
const SUPERBLOCK = 2^16             # residues between cumulative counts

"Part of a target sequence that is in a block."
struct DatabaseSegment
    target::Int                     # number of the sequence, from 1
    start::Int                      # first residue in the sequence
    position::Int                   # position of that residue in the text of the block, from 0
    length::Int
    name::String
    acc::String
    desc::String
end

"An index of a text over a 4 letter alphabet, which ends with a `\$`."
struct FMIndex
    N::Int                          # length of the text
    terminal::Int                   # position of `$` in `bwt`, from 0; it has an A instead
    bwt::Vector{UInt8}              # Burrows-Wheeler transform, 4 residues per byte
    counts::Matrix{UInt16}          # how many of each residue there are since the last superblock
    supercounts::Matrix{UInt32}
    bin::Int                        # residues between `counts`
    starts::NTuple{4,Int}           # rank of the first suffix that starts with each residue
end

struct FMBlock
    segments::UnitRange{Int}        # in the database
    ambiguous::Vector{UnitRange{Int}}   # positions of the residues that were not A, C, G or T
    text::Vector{UInt8}             # 4 residues per byte
    samples::Vector{UInt32}         # one in `sampling` elements of the suffix array of the reversed text
    sampling::Int
    reversed::FMIndex
    direct::FMIndex
end

"A database made by [`makehmmerdb`](@ref)."
struct FMDatabase
    data::Vector{UInt8}
    sampling::Int
    bin::Int
    superblock::Int
    nblocks::Int
    residues::Int
    segments::Vector{DatabaseSegment}
    ambiguous::Vector{UnitRange{Int}}
    blocks_at::Int                  # position in `data` before the first block
end

# --- Making an index -------------------------------------------------------------------

pack4(codes, i) = (codes[i] << 6) | (get(codes, i + 1, 0x00) << 4) | (get(codes, i + 2, 0x00) << 2) | get(codes, i + 3, 0x00)
pack_residues(codes::Vector{UInt8}) = [@inbounds(pack4(codes, i)) for i in 1:4:length(codes)]
residue(packed::Vector{UInt8}, i::Int) = @inbounds (packed[(i >> 2) + 1] >> (6 - 2 * (i & 3))) & 0x03

"Pieces of a sequence that go to one block; `context` residues are also in the previous one."
struct Piece
    sequence::Sequence
    index::Int
    from::Int
    to::Int
    context::Int
end

"Call `f` with the pieces of each block."
function each_block(f, sequences, block_size::Int)
    index = 0
    next = iterate(sequences)
    partial = nothing
    while !isnothing(next) || !isnothing(partial)
        pieces = Piece[]
        size = 0
        function add!(sq, index, done, context, limit)
            to = min(length(sq), done + limit)
            push!(pieces, Piece(sq, index, done - context + 1, to, context))
            size += to - done
        end
        if !isnothing(partial)
            (; sequence, index, from, to) = partial
            add!(sequence, index, to, min(BLOCK_OVERLAP, to - from + 1), block_size)
        end
        while !isnothing(next) && length(pieces) < BLOCK_SEQUENCES && size < block_size
            sq, state = next
            add!(sq, index += 1, 0, 0, max(block_size - size, trunc(Int, block_size * 0.05)))
            next = iterate(sequences, state)
        end
        last_piece = last(pieces)
        partial = last_piece.to < length(last_piece.sequence) ? last_piece : nothing
        f(pieces)
    end
end

"""
    write_fm_database(io, sequences; bin_length=256, sa_freq=8, block_size=50, threads)

Write DNA `sequences` as a database for a fast search, in the format of `makehmmerdb`. See
[`makehmmerdb`](@ref) for the options.
"""
function write_fm_database(
    io::IO, sequences; bin_length::Integer=256, sa_freq::Integer=8, block_size::Real=50, threads::Integer=Threads.nthreads(),
)
    32 <= bin_length <= 4096 && ispow2(bin_length) || throw(ArgumentError("`bin_length` must be a power of 2, at least 32 and at most 4096"))
    sa_freq > 0 && ispow2(sa_freq) || throw(ArgumentError("`sa_freq` must be a power of 2"))
    0 < block_size <= 2000 || throw(ArgumentError("`block_size` must be positive and at most 2000"))
    rng = MersenneRNG(42)
    segments, ambiguous = DatabaseSegment[], UnitRange{Int}[]
    nblocks, residues = 0, 0
    mktemp() do _, blocks # goes after the metadata
        each_block(sequences, round(Int, 1_000_000 * block_size)) do pieces
            first_segment, first_ambiguous = length(segments), length(ambiguous)
            text = UInt8[]
            sizehint!(text, sum(p -> p.to - p.from + 1, pieces) + 1)
            for p in pieces
                sq = p.sequence
                isnucleic(sq.abc) || fail("sequence ", sq.name, " is not a nucleic acid")
                start = isempty(sq.residues) ? 0 : p.from
                push!(segments, DatabaseSegment(p.index, start, length(text), p.to - p.from + 1, sq.name, sq.acc, sq.desc))
                append_residues!(text, ambiguous, view(sq.residues, (p.from):(p.to)), rng)
                residues += p.to - p.from + 1 - p.context
            end
            header(overlap) = UInt32[first_segment, first_ambiguous, overlap, length(segments) - first_segment, length(ambiguous) - first_ambiguous]
            write_block(blocks, text, header, first(pieces).context, Int(bin_length), Int(sa_freq), threads)
            nblocks += 1
        end
        write(io, 0x00, 0x00, 0x04, 0x02, UInt32(sa_freq), UInt32(SUPERBLOCK), UInt32(bin_length))
        write(io, UInt16(nblocks), UInt32(length(segments)), UInt32(length(ambiguous)), UInt64(residues))
        for s in segments
            strings = (s.name, s.acc, s.name, s.desc)
            write(io, UInt32(s.target - 1), UInt64(s.start), UInt32(s.position), UInt32(s.length))
            foreach(x -> write(io, UInt16(ncodeunits(x))), strings)
            foreach(x -> write(io, x, 0x00), strings)
        end
        foreach(r -> write(io, UInt32(first(r)), UInt32(last(r))), ambiguous)
        seekstart(blocks)
        write(io, blocks)
    end
    return nothing
end

"Add residues to the text as codes 1 to 4. Those that are ambiguous are replaced at random."
function append_residues!(text::Vector{UInt8}, ambiguous::Vector{UnitRange{Int}}, dsq::AbstractVector{UInt8}, rng::MersenneRNG)
    in_run = false
    for x in dsq
        was_ambiguous = x > 3
        if was_ambiguous
            position = length(text)
            if in_run
                ambiguous[end] = first(ambiguous[end]):position
            else
                push!(ambiguous, position:position)
            end
            x = trunc(UInt8, rand_uniform(rng) * 4)
        end
        in_run = was_ambiguous
        push!(text, x + 0x01)
    end
end

function write_block(io::IO, text::Vector{UInt8}, header, overlap::Int, bin::Int, sampling::Int, threads::Integer)
    push!(text, 0x00)
    reversed = push!(reverse!(text[1:(end - 1)]), 0x00)
    function index(text, samples)
        SA = Vector{Int32}(undef, length(text))
        suffix_array!(SA, text, 5)
        return make_index(SA, text, bin), samples ? sample(SA, sampling) : UInt32[]
    end
    other = threads > 1 ? Threads.@spawn(index(reversed, true)) : nothing
    direct, _ = index(text, false)
    backward, samples = isnothing(other) ? index(reversed, true) : fetch(other)
    write(io, UInt64(length(text)), UInt32(backward.terminal), header(overlap))
    write(io, pack_residues(max.(text, 0x01) .- 0x01), backward.bwt, samples, backward.counts, backward.supercounts)
    write(io, UInt64(length(text)), UInt32(direct.terminal), header(0))
    write(io, direct.bwt, direct.counts, direct.supercounts)
end

# the element of the first suffix, the `$`, is never used
sample(SA::Vector{Int32}, sampling::Int) = UInt32[j == 0 || j == length(SA) ? 0 : SA[j + 1] for j in 0:sampling:length(SA)]

function make_index(SA::Vector{Int32}, text::Vector{UInt8}, bin::Int)
    N = length(SA)
    nbins, nsuper = 1 + cld(N, bin), 1 + cld(N, SUPERBLOCK)
    counts, supercounts = zeros(UInt16, 4, nbins), zeros(UInt32, 4, nsuper)
    bwt = Vector{UInt8}(undef, N)
    since, total = zeros(UInt16, 4), zeros(UInt32, 4)
    terminal = 0
    @inbounds for j in 1:N
        i = SA[j]
        i == 0 && (terminal = j - 1)
        x = i == 0 ? 0x00 : text[i] - 0x01 # the `$` has an A instead
        bwt[j] = x
        since[x + 1] += 0x0001
        total[x + 1] += 0x00000001
        if j % bin == 0
            counts[:, j ÷ bin + 1] .= since
            if j % SUPERBLOCK == 0
                supercounts[:, j ÷ SUPERBLOCK + 1] .= total
                fill!(since, 0x0000)
            end
        end
    end
    counts[:, nbins] .= since
    supercounts[:, nsuper] .= total
    return FMIndex(N, terminal, pack_residues(bwt), counts, supercounts, bin, first_ranks(total))
end

"Rank of the first suffix that starts with each residue, given how many of each there are in the text, where the `\$` counts as an A."
function first_ranks(total)
    a, c, g, _ = Int.(Tuple(total))
    return (1, a, a + c, a + c + g)
end
last_rank(index::FMIndex, c::Int) = c == 3 ? index.N - 1 : index.starts[c + 2] - 1

# --- Reading --------------------------------------------------------------------------

"Does a file start as the databases of `makehmmerdb` do?"
is_fm_database(data::Vector{UInt8}) = length(data) > 38 && data[1] <= 1 && view(data, 2:4) == [0x00, 0x04, 0x02]

function FMDatabase(data::Vector{UInt8})
    is_fm_database(data) || fail("the file is not a database made by makehmmerdb")
    io = IOBuffer(data; read=true, write=false)
    get(T) = Int(ltoh(read(io, T)))
    try
        read(io, UInt8) == 0 || fail("the database has only one index for each block")
        skip(io, 3)
        sampling, superblock, bin = get(UInt32), get(UInt32), get(UInt32)
        nblocks, nsegments, nambiguous, residues = get(UInt16), get(UInt32), get(UInt32), get(UInt64)
        ispow2(sampling) && superblock == SUPERBLOCK && ispow2(bin) && 32 <= bin <= 4096 || fail("the database of makehmmerdb is corrupt")
        segments = map(1:nsegments) do _
            target, start, position, len = get(UInt32) + 1, get(UInt64), get(UInt32), get(UInt32)
            lengths = [get(UInt16) for _ in 1:4]
            name, acc, _, desc = [String(read(io, n + 1)[1:n]) for n in lengths]
            DatabaseSegment(target, start, position, len, name, acc, desc)
        end
        ambiguous = [(a = get(UInt32); a:get(UInt32)) for _ in 1:nambiguous]
        return FMDatabase(data, sampling, bin, superblock, nblocks, residues, segments, ambiguous, position(io))
    catch e
        e isa Union{EOFError,ArgumentError,BoundsError} || rethrow()
        fail("the database of makehmmerdb is truncated")
    end
end

"Call `f` with each [`FMBlock`](@ref) of the database."
function each_block(f, db::FMDatabase)
    io = IOBuffer(db.data; read=true, write=false)
    seek(io, db.blocks_at)
    array(T, dims...) = (x = Array{T}(undef, dims...); read!(io, x); T === UInt8 || (x .= ltoh.(x)); x)
    function index(text_too::Bool)
        N = Int(ltoh(read(io, UInt64)))
        terminal, segment, ambiguous, _, nsegments, nambiguous = Int.(array(UInt32, 6))
        nbytes = cld(N, 4)
        text = text_too ? array(UInt8, nbytes) : UInt8[]
        bwt = array(UInt8, nbytes)
        samples = text_too ? array(UInt32, 1 + N ÷ db.sampling) : UInt32[]
        counts = array(UInt16, 4, 1 + cld(N, db.bin))
        supercounts = array(UInt32, 4, 1 + cld(N, db.superblock))
        fm = FMIndex(N, terminal, bwt, counts, supercounts, db.bin, first_ranks(view(supercounts, :, size(supercounts, 2))))
        return fm, text, samples, (segment + 1):(segment + nsegments), db.ambiguous[(ambiguous + 1):(ambiguous + nambiguous)]
    end
    for _ in 1:(db.nblocks)
        block = try
            reversed, text, samples, segments, ambiguous = index(true)
            FMBlock(segments, ambiguous, text, samples, db.sampling, reversed, first(index(false)))
        catch e
            e isa Union{EOFError,ArgumentError,BoundsError} || rethrow()
            fail("the database of makehmmerdb is truncated")
        end
        f(block)
    end
end

# --- Queries --------------------------------------------------------------------------

"""
How many A, C, G and T there are in the first `n` elements of the transform. Counts from the
closest bin, as the format has it: `counts` start from zero in each superblock.
"""
function occurrences(index::FMIndex, n::Int)
    bin = index.bin
    b = n ÷ bin
    s = n ÷ SUPERBLOCK
    a, c, g, t = ntuple(x -> Int(@inbounds index.supercounts[x, s + 1]), 4)
    if b != s * (SUPERBLOCK ÷ bin)
        a, c, g, t = (a, c, g, t) .+ ntuple(x -> Int(@inbounds index.counts[x, b + 1]), 4)
    end
    rest = n - b * bin
    byte = (b * bin) >> 2
    low = 0x5555555555555555
    bwt = index.bwt
    while rest > 0
        # the first residue goes to the high bits; the rest are masked out
        word = load_word(bwt, byte)
        mask = rest >= 32 ? low : low & ~(typemax(UInt64) >> (2 * rest))
        hi, lo = (word >> 1) & mask, word & mask
        nt = count_ones(hi & lo)
        ng, nc = count_ones(hi) - nt, count_ones(lo) - nt
        a += min(rest, 32) - nt - ng - nc
        c += nc
        g += ng
        t += nt
        rest -= 32
        byte += 8
    end
    return (a - (n > index.terminal), c, g, t)
end

function load_word(bytes::Vector{UInt8}, offset::Int)
    offset + 8 <= length(bytes) && return GC.@preserve bytes ntoh(unsafe_load(Ptr{UInt64}(pointer(bytes, offset + 1))))
    word = zero(UInt64)
    for i in 1:8
        word = (word << 8) | get(bytes, offset + i, 0x00)
    end
    return word
end

"Position in the (reversed) text of the suffix of the given rank."
function locate(block::FMBlock, rank::Int)
    index = block.reversed
    steps = 0
    while rank != index.terminal && rank % block.sampling != 0
        c = Int(residue(index.bwt, rank))
        rank = index.starts[c + 1] + occurrences(index, rank)[c + 1]
        steps += 1
    end
    return steps + (rank == index.terminal ? 0 : Int(@inbounds block.samples[rank ÷ block.sampling + 1]))
end

"""
Digital residues of the text from position `first`, which counts from 0, on the given strand.
With `ambiguities`, those that were ambiguous are N.
"""
function read_text!(out::Vector{UInt8}, block::FMBlock, first::Int, len::Int, complement::Bool, abc::Alphabet; ambiguities::Bool)
    complement && (first = block.reversed.N - 1 - (first + len))
    resize!(out, len)
    for i in 1:len
        @inbounds out[i] = residue(block.text, first + i - 1)
    end
    if ambiguities
        ranges = block.ambiguous
        r = searchsortedfirst(ranges, first; by=last)
        while r <= length(ranges) && ranges[r].start < first + len
            run = intersect(ranges[r], first:(first + len - 1))
            fill!(view(out, run .- first .+ 1), unknowncode(abc))
            r += 1
        end
    end
    complement && reverse_complement!(out, abc)
    return out
end
