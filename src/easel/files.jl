"Decompress gzip data, which may consist of several concatenated members."
function gunzip(bytes::Vector{UInt8})
    try
        return transcode(GzipDecompressor, bytes)
    catch e
        e isa InterruptException && rethrow()
        return fail("invalid gzip data: ", sprint(showerror, e))
    end
end
