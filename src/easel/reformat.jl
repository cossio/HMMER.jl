# Conversion between sequence file formats (Easel's `esl-reformat`).

"""
    esl_reformat(format, seqfile; informat=nothing)

Convert a sequence or alignment file to another format.

`format` is the name of the output format, either for unaligned sequences (`"fasta"`,
`"hmmpgmd"`) or for alignments (`"a2m"`, `"afa"`, `"clustal"`, `"clustallike"`, `"pfam"`,
`"phylip"`, `"phylips"`, `"psiblast"`, `"selex"`, `"stockholm"`). An alignment can be converted
to unaligned sequences, but not the other way around. Only Stockholm, Pfam and PHYLIP files can
hold more than one alignment.

`informat` is the name of the input format: any of the above, or `"embl"`, `"uniprot"`,
`"genbank"`, `"ddbj"` or `"daemon"`. By default it is detected from the file name and contents.

Returns a named tuple `(; o)` with the path of the reformatted file. With the `"hmmpgmd"`
format, a map from sequence numbers to names is also written to `seqfile * ".map"`.
"""
function esl_reformat(format, seqfile::AbstractString; informat = nothing)
    fmt = output_format(format)
    isnothing(informat) || known_format(ALL_FORMATS, informat, "input seqfile")
    if haskey(MSA_FORMATS, fmt)
        return esl_reformat(fmt, MSAReader(seqfile; format = informat))
    end
    id_map = fmt === :hmmpgmd ? string(seqfile, ".map") : nothing
    return esl_reformat(fmt, SequenceReader(seqfile; format = informat); id_map)
end

"""
    esl_reformat(format, records; id_map=nothing)

Write an [`MSA`](@ref), or any iterable of `MSA`s or of [`Sequence`](@ref)s, to a new file.
With the `"hmmpgmd"` format, `id_map` is an optional path where the names of the sequences are
written.
"""
function esl_reformat(format, records; id_map = nothing)
    fmt = output_format(format)
    o = tempname()
    try
        open(o, "w") do io
            if haskey(MSA_FORMATS, fmt)
                write_alignments(io, fmt, records)
            elseif fmt === :fasta
                write_fasta(io, unaligned(records))
            else
                write_hmmpgmd(io, unaligned(records), id_map)
            end
        end
    catch
        rm(o; force = true)
        rethrow()
    end
    return (; o)
end
esl_reformat(format, msa::MSA; kws...) = esl_reformat(format, (msa,); kws...)

function output_format(format)
    fmt = known_format(ALL_FORMATS, format, "output seqfile")
    haskey(MSA_FORMATS, fmt) || fmt in (:fasta, :hmmpgmd) || fail("can't write files in ", format, " format")
    return fmt
end

"""
    unaligned_sequences(msa) -> Vector{Sequence}

The sequences of an alignment without its gaps. `Sequence(msa, i)` is the one of row `i`.
"""
unaligned_sequences(msa::MSA) = [Sequence(msa, i) for i in 1:nseq(msa)]

"Iterate over the sequences in `records`, which may be alignments."
unaligned(records) = Iterators.flatten(x isa MSA ? unaligned_sequences(x) : (x,) for x in records)

"""
    write_fasta(output, sequences)

Write any iterable of sequences to a file or `IO`.
"""
write_fasta(path::AbstractString, sequences) = open(io -> write_fasta(io, sequences), path, "w")
write_fasta(io::IO, sequences) = write_buffered(write_fasta, io, sequences)

function write_alignments(io::IO, format::Symbol, records)
    for (i, msa) in enumerate(records)
        msa isa MSA || fail("unaligned sequences can't be written in ", MSA_FORMATS[format], " format")
        i == 1 || ismultirecord(format) || fail(
            "Input file contains >1 alignments, but ", MSA_FORMATS[format],
            " formatted output file can only contain 1",
        )
        write_msa(io, msa, format)
    end
    return nothing
end

"Call `f(buffer, record)` on all records, and write the buffer to `io` whenever it gets large."
function write_buffered(f, io::IO, records)
    buffer = IOBuffer()
    for record in records
        f(buffer, record)
        position(buffer) > 2^20 && write(io, take!(buffer))
    end
    write(io, take!(buffer))
    return nothing
end

# Sequences in hmmpgmd files are named by their number and the number of the database they
# belong to. A header has the number of residues and sequences, both total and by database.
function write_hmmpgmd(io::IO, records, id_map)
    sequences = collect(Sequence, records)
    n = length(sequences)
    timestamp = Libc.strftime("%a %b %e %H:%M:%S %Y", time())
    print(io, '#', sum(length, sequences; init = 0), ' ', n, " 1 ", n, ' ', n, ' ', timestamp, '\n')
    write_buffered(io, enumerate(sequences)) do buffer, (i, sq)
        write_fasta(buffer, Sequence("$i 1", sq.residues, sq.abc; sq.acc))
    end
    isnothing(id_map) && return nothing
    open(id_map, "w") do map_io
        print(map_io, n, '\n')
        write_buffered(map_io, enumerate(sequences)) do buffer, (i, sq)
            print(buffer, i, ' ', sq.name, ' ', something(sq.desc, ""), '\n')
        end
    end
    return nothing
end
