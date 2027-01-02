"Decompress gzip data, which may consist of several concatenated members."
function gunzip(bytes::Vector{UInt8})
    try
        return transcode(GzipDecompressor, bytes)
    catch e
        e isa InterruptException && rethrow()
        return fail("invalid gzip data: ", sprint(showerror, e))
    end
end

"""
Return `f(io)`, where `io` has the contents of a binary file and is at byte `pos` (from 1). The `path` of the
file is for the messages of errors, like that for a file that ends too early.
"""
function read_binary(f, bytes::Vector{UInt8}, pos::Int, path::AbstractString)
    io = seek(IOBuffer(bytes), pos - 1)
    try
        return f(io)
    catch e
        e isa EOFError || rethrow()
        return fail("bad format in binary file ", path, ": premature end of file")
    end
end

read_numbers(io::IO, ::Type{T}, n::Int) where {T} = ntuple(_ -> read(io, T), n)

"Read a string of `n` bytes, which a zero follows."
function read_string(io::IO, n::Integer, path)
    n in 0:bytesavailable(io) || throw(EOFError())
    s = String(read(io, n))
    read(io, UInt8) == 0x00 || fail("bad format in binary file ", path)
    return s
end
