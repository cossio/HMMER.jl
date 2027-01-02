# Easel's SSI index files: where to find the records of other files, by name. All numbers in
# them are big-endian.

const SSI_MAGIC = 0xd3d3c9b3

"A record to index: its name, the number of its file, and the offset of its first byte."
struct IndexedRecord
    name::String
    file::Int
    offset::Int
    data_offset::Int
    length::Int
end
IndexedRecord(name, file, offset) = IndexedRecord(name, file, offset, 0, 0)

"""
Write an SSI index of `records`, which are in the files with the given paths. `aliases` are
pairs of a secondary name and the name of a record.
"""
function write_ssi(io::IO, paths::Vector{String}, records::Vector{IndexedRecord}, aliases::Vector{Pair{String, String}})
    records = sort(records; by = r -> r.name)
    aliases = sort(aliases; by = first)
    check_unique([r.name for r in records], "primary")
    check_unique(map(first, aliases), "secondary")
    width(names) = maximum(ncodeunits, names; init = -1) + 1
    flen, plen, slen = width(paths), width(r.name for r in records), width(map(first, aliases))
    file_size, record_size, alias_size = flen + 16, plen + 26, slen + plen
    files_at = 78
    records_at = files_at + file_size * length(paths)
    aliases_at = records_at + record_size * length(records)
    number(x::Integer) = write(io, hton(x))
    text(s, n) = write(io, s) + sum(_ -> write(io, 0x00), 1:(n - ncodeunits(s)); init = 0)

    foreach(number, (SSI_MAGIC, UInt32(0), UInt32(sizeof(Int64))))
    foreach(number, (UInt16(length(paths)), UInt64(length(records)), UInt64(length(aliases))))
    foreach(x -> number(UInt32(x)), (flen, plen, slen, file_size, record_size, alias_size))
    foreach(x -> number(Int64(x)), (files_at, records_at, aliases_at))
    for path in paths
        text(basename(path), flen)
        foreach(_ -> number(UInt32(0)), 1:4) # format, flags, and line lengths
    end
    for r in records
        text(r.name, plen)
        number(UInt16(r.file - 1))
        foreach(x -> number(Int64(x)), (r.offset, r.data_offset, r.length))
    end
    for (alias, name) in aliases
        text(alias, slen)
        text(name, plen)
    end
    return nothing
end

function check_unique(names::Vector{String}, what) # which are sorted
    for i in 2:length(names)
        names[i] == names[i - 1] &&
            fail("SSI index construction failed:\n  ", what, " keys not unique: '", names[i], "' occurs more than once")
    end
    return
end

"""
    SSIIndex(path)

An SSI index, as made by `hmmpress` or `hmmfetch --index`. Find records in it with
[`find_record`](@ref).
"""
struct SSIIndex
    path::String
    bytes::Vector{UInt8}
    files::Vector{String}
    offset_size::Int
    nrecords::Int
    naliases::Int
    record_width::Int           # of names
    alias_width::Int
    record_size::Int
    alias_size::Int
    records_at::Int
    aliases_at::Int
end

function SSIIndex(path::AbstractString)
    bytes = Mmap.mmap(path)
    return read_binary(io -> SSIIndex(io, path, bytes), bytes, 1, path)
end

function SSIIndex(io::IO, path::AbstractString, bytes::Vector{UInt8})
    number(T) = ntoh(read(io, T))
    number(UInt32) == SSI_MAGIC || fail(path, " is not an SSI index")
    number(UInt32)
    offset_size = Int(number(UInt32))
    offset_size in (4, 8) || fail("bad format in SSI index ", path)
    offset() = offset_size == 4 ? Int(number(UInt32)) : Int(number(Int64))
    nfiles, nrecords, naliases = Int(number(UInt16)), Int(number(UInt64)), Int(number(UInt64))
    flen, plen, slen, file_size, record_size, alias_size = ntuple(_ -> Int(number(UInt32)), 6)
    files_at, records_at, aliases_at = offset(), offset(), offset()
    min(nrecords, naliases, files_at, records_at, aliases_at) >= 0 &&
        files_at + Int128(nfiles) * file_size <= length(bytes) &&
        records_at + Int128(nrecords) * record_size <= length(bytes) &&
        aliases_at + Int128(naliases) * alias_size <= length(bytes) &&
        file_size >= flen && record_size >= plen + 10 + 2offset_size && alias_size >= slen + plen ||
        fail("bad format in SSI index ", path)
    files = [padded_string(bytes, files_at + (i - 1) * file_size, flen) for i in 1:nfiles]
    return SSIIndex(path, bytes, files, offset_size, nrecords, naliases, plen, slen, record_size, alias_size, records_at, aliases_at)
end

"The text in a field of `width` bytes, padded with zeros, that is after the first `offset` bytes."
function padded_string(bytes::Vector{UInt8}, offset::Int, width::Int)
    field = view(bytes, (offset + 1):(offset + width))
    return String(field[1:(something(findfirst(==(0x00), field), width + 1) - 1)])
end

"""
    find_record(index, name) -> IndexedRecord or nothing

Find a record by its name or secondary name.
"""
function find_record(index::SSIIndex, name::AbstractString)
    at = find_sorted(index.bytes, index.records_at, index.nrecords, index.record_size, index.record_width, name)
    if isnothing(at)
        at = find_sorted(index.bytes, index.aliases_at, index.naliases, index.alias_size, index.alias_width, name)
        isnothing(at) && return nothing
        name = padded_string(index.bytes, at + index.alias_width, index.record_width)
        at = find_sorted(index.bytes, index.records_at, index.nrecords, index.record_size, index.record_width, name)
        isnothing(at) && fail("bad format in SSI index ", index.path)
    end
    io = seek(IOBuffer(index.bytes), at + index.record_width)
    number(T) = Int(ntoh(read(io, T)))
    offset() = number(index.offset_size == 4 ? UInt32 : Int64)
    return IndexedRecord(name, number(UInt16) + 1, offset(), offset(), number(Int64))
end

function find_sorted(bytes, start::Int, n::Int, size::Int, width::Int, name::AbstractString)
    lo, hi = 0, n - 1
    while lo <= hi
        mid = (lo + hi) ÷ 2
        at = start + mid * size
        x = padded_string(bytes, at, width)
        x == name && return at
        x < name ? (lo = mid + 1) : (hi = mid - 1)
    end
    return nothing
end
