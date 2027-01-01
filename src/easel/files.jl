"Decompress gzip data, which may consist of several concatenated members."
function gunzip(bytes::Vector{UInt8})
    try
        return transcode(GzipDecompressor, bytes)
    catch e
        e isa InterruptException && rethrow()
        return fail("invalid gzip data: ", sprint(showerror, e))
    end
end

"A position in the contents of a binary file, whose path is for the messages of errors."
mutable struct ByteCursor
    bytes::Vector{UInt8}
    pos::Int
    path::String
end

"Move `n` bytes forward; returns where they start."
function advance!(c::ByteCursor, n::Int)
    at = c.pos
    0 <= n <= length(c.bytes) - at + 1 || fail("bad format in binary file ", c.path, ": premature end of file")
    c.pos += n
    return at
end

"Read a number, or a tuple of them."
function read_value!(c::ByteCursor, ::Type{T}) where {T}
    at = advance!(c, sizeof(T))
    return GC.@preserve c unsafe_load(Ptr{T}(pointer(c.bytes, at)))
end

"Fill an array."
function read_values!(c::ByteCursor, out::Array{T}) where {T}
    at = advance!(c, sizeof(out))
    GC.@preserve c out unsafe_copyto!(Ptr{UInt8}(pointer(out)), pointer(c.bytes, at), sizeof(out))
    return out
end

"Read a string of `n` bytes, which a zero follows."
function read_string!(c::ByteCursor, n::Int)
    at = advance!(c, n + 1)
    c.bytes[at + n] == 0x00 || fail("bad format in binary file ", c.path)
    return String(c.bytes[at:(at + n - 1)])
end
