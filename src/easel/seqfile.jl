# Reading and writing sequence files (Easel's `esl_sqio_*`).

const SEQUENCE_FORMATS = Dict(
    :fasta => "FASTA",
    :embl => "EMBL",
    :uniprot => "UniProt",
    :genbank => "GenBank",
    :ddbj => "DDBJ",
    :hmmpgmd => "hmmpgmd",
    :daemon => "daemon",
)
const UNSUPPORTED_FORMATS = Dict(:ncbi => "NCBI", :fmindex => "fmindex")
const ALL_FORMATS = merge(SEQUENCE_FORMATS, UNSUPPORTED_FORMATS, MSA_FORMATS)

"""
    SequenceReader(input; format=nothing, abc=nothing)

Iterate over the sequences ([`Sequence`](@ref)) in a file or `IO`.

`format` is the name of the file format: `"fasta"`, `"embl"`, `"uniprot"`, `"genbank"`,
`"ddbj"`, `"hmmpgmd"`, `"daemon"`, or any of the alignment formats of [`MSAReader`](@ref), from
which unaligned sequences are obtained. By default it is detected from the file name and
contents.

Sequences are kept as text by default. If `abc` is an [`Alphabet`](@ref) they are digitized,
and with `abc=:guess` the alphabet is guessed first, and is then found in the field `abc`.
"""
mutable struct SequenceReader <: RecordReader{Sequence}
    const lines::LineReader
    const source::String                   # file name, or an empty string
    const format::Symbol
    const abc::Union{Alphabet, Nothing}
    const inmap::Vector{UInt8}
    const msas::Union{MSAReader, Nothing}   # if the file is an alignment
    msa::Union{MSA, Nothing}                # its current alignment ...
    row::Int                               # ... and the last row read from it
end
SequenceReader(path::AbstractString; kws...) = SequenceReader(read_file(path), path; kws...)
SequenceReader(io::IO; kws...) = SequenceReader(maybe_gunzip(read(io)), ""; kws...)

function SequenceReader(data::Vector{UInt8}, source::AbstractString; format = nothing, abc = nothing)
    if isnothing(format)
        fmt = guess_sequence_format(data, source)
    else
        fmt = known_format(ALL_FORMATS, format, "sequence file")
        haskey(UNSUPPORTED_FORMATS, fmt) && fail(
            fmt === :ncbi ? "NCBI BLAST databases" : "fmindex files",
            " are not supported; use a FASTA file instead",
        )
    end
    if isnothing(fmt) || haskey(MSA_FORMATS, fmt)
        msas = try
            MSAReader(data, source; format = fmt, abc)
        catch e
            (isnothing(fmt) && e isa HMMERError) || rethrow()
            fail("Couldn't determine format of sequence file ", source, "\n", e.msg)
        end
        return SequenceReader(msas.lines, source, msas.format, msas.abc, msas.inmap, msas, nothing, 0)
    end
    r = SequenceReader(LineReader(data), source, fmt, nothing, sequence_inmap(fmt, nothing), nothing, nothing, 0)
    isempty(data) && sequence_fail(r, "Couldn't determine format: the file is empty")
    fmt === :hmmpgmd && skip_hmmpgmd_header!(r)
    if abc === :guess
        abc = guess_first_alphabet(r)
        isnothing(abc) && fail("Unable to guess alphabet for sequence file ", source)
    end
    isnothing(abc) && return r
    return SequenceReader(r.lines, source, fmt, abc, sequence_inmap(fmt, abc), nothing, nothing, 0)
end

Base.show(io::IO, r::SequenceReader) = print(io, "SequenceReader(", repr(r.source), ", ", repr(r.format), ")")

"""
    read_sequences(input; format=nothing, abc=nothing)

Read all sequences of a file or `IO`. See [`SequenceReader`](@ref) for the arguments.
"""
read_sequences(input; kws...) = collect(SequenceReader(input; kws...))

sequence_fail(r::SequenceReader, msg...) =
    fail("Parse failed", isempty(r.source) ? "" : " (sequence file $(r.source))", ":\n", msg...)
"Fail with the number of the line that has byte `pos`."
sequence_fail_at(r::SequenceReader, pos::Int, msg...) =
    sequence_fail(r, "Line ", 1 + count(==(0x0a), @view(r.lines.data[1:min(pos - 1, end)])), ": ", msg...)

"Format of a file, or `nothing` if it could only be an alignment."
function guess_sequence_format(data::Vector{UInt8}, source::AbstractString)
    endswith(source, ".fa") && return :fasta
    endswith(source, ".gb") && return :genbank
    lines = LineReader(data)
    while (line = nextline!(lines)) !== nothing
        all(i -> isspacebyte(data[i]), line) && continue
        hasprefix(data, line, ">") && return :fasta
        hasprefix(data, line, "ID   ") && return :embl
        hasprefix(data, line, "LOCUS   ") && return :genbank
        contains_bytes(data, line, "Genetic Sequence Data Bank") && return :genbank
        break
    end
    return nothing
end

"The input map of a sequence format: from byte `c` (at `c + 1`) to a residue code or character."
function sequence_inmap(format::Symbol, abc::Union{Alphabet, Nothing})
    if isnothing(abc)
        inmap = fill(DSQ_ILLEGAL, 256)
        foreach(c -> inmap[UInt8(c) + 1] = UInt8(c), ['A':'Z'; 'a':'z'; '*'])
    else
        inmap = copy(abc.inmap)
        inmap[UInt8('-') + 1] = DSQ_ILLEGAL
    end
    foreach(c -> inmap[UInt8(c) + 1] = DSQ_IGNORED, " \t\r\n")
    if format in (:embl, :uniprot, :genbank, :ddbj)
        foreach(c -> inmap[UInt8(c) + 1] = DSQ_IGNORED, '0':'9')
    end
    return inmap
end

"The first line of the next sequence, or `nothing` if there are no more. Not for alignments."
function first_line!(r::SequenceReader)
    data = r.lines.data
    isfirst(line) = r.format in (:genbank, :ddbj) ? hasprefix(data, line, "LOCUS   ") :
        !all(i -> isspacebyte(data[i]), line)
    line = nextline!(r.lines)
    while !isnothing(line) && !isfirst(line)
        line = nextline!(r.lines)
    end
    return line
end

function has_next(r::SequenceReader)
    isnothing(r.msas) && return lookahead(() -> !isnothing(first_line!(r)), r.lines)
    pos, lineno = r.lines.pos, r.lines.lineno
    try
        return next_alignment!(r)
    catch e
        # go back, for `read_next` to fail in the same way
        r.lines.pos, r.lines.lineno = pos, lineno
        return e isa HMMERError || rethrow()
    end
end

"Read a sequence; `nothing` at the end of the input."
function read_next(r::SequenceReader)
    r.format in (:fasta, :hmmpgmd, :daemon) && return read_fasta(r)
    isnothing(r.msas) || return read_from_msa(r)
    header = r.format in (:embl, :uniprot) ? embl_header(r) : genbank_header(r)
    isnothing(header) && return nothing
    name, acc, desc = header
    residues = read_residues!(r, UInt8('/'))
    end_record!(r)
    return Sequence(name, acc, desc, residues, r.abc, nothing, -1)
end

"Read residues up to the next `terminator`, or the end of the file."
function read_residues!(r::SequenceReader, terminator::UInt8)
    data = r.lines.data
    start = r.lines.pos
    stop = something(findnext(==(terminator), data, start), length(data) + 1) - 1
    residues = UInt8[]
    append_symbols!(residues, r.inmap, data, start:stop) || illegal_character(r, start:stop)
    r.lines.pos = stop + 1
    return residues
end
function illegal_character(r::SequenceReader, range)
    data = r.lines.data
    pos = range[findfirst(i -> r.inmap[data[i] + 1] == DSQ_ILLEGAL, range)]
    c = data[pos]
    c < 0x80 && sequence_fail_at(r, pos, "illegal character ", Char(c))
    return sequence_fail_at(r, pos, "non-ASCII character in sequence")
end

# ---------------------------------------------------------------------------------------
# FASTA, and the variants of it used by HMMER's daemons

substring(data::Vector{UInt8}, start::Int, stop::Int) =
    stop < start ? "" : GC.@preserve data unsafe_string(pointer(data, start), stop - start + 1)

function read_fasta(r::SequenceReader)
    header = fasta_header!(r)
    isnothing(header) && return nothing
    name, desc = header
    daemon = r.format === :daemon
    residues = read_residues!(r, UInt8(daemon ? '/' : '>'))
    daemon && end_daemon_record!(r)
    return Sequence(name, "", desc, residues, r.abc, nothing, -1)
end

"Read `>name description`, leaving the reader at the start of the residues."
function fasta_header!(r::SequenceReader)
    data = r.lines.data
    n = length(data)
    i = r.lines.pos
    @inbounds begin
        while i <= n && isspacebyte(data[i])
            i += 1
        end
        i > n && return nothing
        data[i] == UInt8('>') ||
            sequence_fail_at(r, i, "unexpected char ", Char(data[i]), "; expected FASTA to start with >")
        i += 1
        while i <= n && isblankbyte(data[i])
            i += 1
        end
        start = i
        while i <= n && !isspacebyte(data[i])
            i += 1
        end
        i == start && sequence_fail_at(r, i, "no FASTA name found")
        name = substring(data, start, i - 1)
        while i <= n && isblankbyte(data[i])
            i += 1
        end
        start = i
        # Ctrl-A separates the descriptions of identical sequences in NCBI files: keep the first
        while i <= n && data[i] != 0x0a && data[i] != 0x0d && data[i] != 0x01
            i += 1
        end
        desc = substring(data, start, i - 1)
        while i <= n && data[i] != 0x0a && data[i] != 0x0d
            i += 1
        end
    end
    r.lines.pos = i
    return name, desc
end

"Skip the `#` line at the start of a hmmpgmd file."
function skip_hmmpgmd_header!(r::SequenceReader)
    data = r.lines.data
    i = findfirst(!isspacebyte, data)
    !isnothing(i) && data[i] == UInt8('#') || sequence_fail(r, "hmmpgmd file expected to start with #")
    i = findnext(c -> c == 0x0a || c == 0x0d, data, i)
    isnothing(i) && sequence_fail(r, "no sequences follow the first line of the hmmpgmd file")
    r.lines.pos = i
    return nothing
end

"Skip the `//` line at the end of a query to the daemons. Only blank lines can follow it."
function end_daemon_record!(r::SequenceReader)
    data = r.lines.data
    i = r.lines.pos
    i > length(data) && sequence_fail(r, "Unexpected EOF; file truncated?")
    i < length(data) && data[i + 1] == UInt8('/') ||
        sequence_fail_at(r, i, "did not find // terminator at end of seq record")
    nextline!(r.lines)
    more = findnext(!isspacebyte, data, r.lines.pos)
    isnothing(more) || sequence_fail_at(r, more, "expected only one sequence in daemon format")
    return nothing
end

# ---------------------------------------------------------------------------------------
# EMBL, UniProt, GenBank and DDBJ

"First field of a line, delimited by any of the characters in `delimiters`; `nothing` if empty."
function field(data, line, delimiters::String)
    isdelimiter(i) = data[i] in codeunits(delimiters)
    i = findfirst(!isdelimiter, line)
    isnothing(i) && return nothing
    rest = line[i:end]
    j = findfirst(isdelimiter, rest)
    return bytestring(data, isnothing(j) ? rest : rest[1:(j - 1)])
end
append_desc(desc, data, line) =
    string(desc, isempty(desc) ? "" : " ", bytestring(data, trimright(isspacebyte, data, line)))

"The next line of a header, which must exist."
function header_line!(r::SequenceReader, what)
    line = nextline!(r.lines)
    isnothing(line) && sequence_fail_at(r, length(r.lines.data), "failed to find ", what, " line")
    return line
end

function embl_header(r::SequenceReader)
    data = r.lines.data
    line = first_line!(r)
    isnothing(line) && return nothing
    hasprefix(data, line, "ID   ") || sequence_fail_at(r, first(line), "failed to find ID line")
    name = field(data, line[6:end], " ;")
    isnothing(name) && sequence_fail_at(r, first(line), "failed to parse name on ID line")
    acc = desc = ""
    while !hasprefix(data, line, "SQ   ")
        line = header_line!(r, "SQ")
        if hasprefix(data, line, "AC   ") && isempty(acc)
            acc = field(data, line[6:end], ";")
            isnothing(acc) && sequence_fail_at(r, first(line), "failed to parse accession on AC line")
        elseif hasprefix(data, line, "DE   ")
            desc = append_desc(desc, data, line[6:end])
        end
    end
    return name, acc, desc
end

function genbank_header(r::SequenceReader)
    data = r.lines.data
    line = first_line!(r)
    isnothing(line) && return nothing
    name = field(data, line[13:end], " ")
    isnothing(name) && sequence_fail_at(r, first(line), "failed to parse name on LOCUS line")
    acc = desc = ""
    while !hasprefix(data, line, "ORIGIN")
        line = header_line!(r, "ORIGIN")
        if hasprefix(data, line, "VERSION   ")
            acc = field(data, line[13:end], " \t")
            isnothing(acc) && sequence_fail_at(r, first(line), "failed to parse VERSION line")
        elseif hasprefix(data, line, "DEFINITION ")
            desc = append_desc(desc, data, line[13:end])
        end
    end
    return name, acc, desc
end

"Skip the `//` line at the end of an EMBL or GenBank record."
function end_record!(r::SequenceReader)
    data = r.lines.data
    i = r.lines.pos
    i > length(data) && sequence_fail(r, "Unexpected EOF; file truncated?")
    data[i - 1] == 0x0a && i < length(data) && data[i + 1] == UInt8('/') ||
        sequence_fail_at(r, i, "did not find // terminator at end of seq record")
    nextline!(r.lines)
    return nothing
end

# ---------------------------------------------------------------------------------------
# Unaligned sequences from alignments

"Unless the current alignment has sequences left, go to the next one that has any; `false` if there is none."
function next_alignment!(r::SequenceReader)
    while isnothing(r.msa) || r.row >= nseq(r.msa)
        r.msa = read_next(r.msas)
        r.row = 0
        isnothing(r.msa) && return false
    end
    return true
end

function read_from_msa(r::SequenceReader)
    next_alignment!(r) || return nothing
    r.row += 1
    return Sequence(r.msa, r.row)
end

"""
    Sequence(msa::MSA, i)

The unaligned sequence `i` of an alignment, with its name, accession and description.
"""
function Sequence(msa::MSA, i::Integer)
    row = msa.rows[i]
    abc = msa.abc
    keep = isnothing(abc) ? [c ∉ codeunits("-_.~") for c in row] : [!isgap(abc, x) && !ismissingdata(abc, x) for x in row]
    annotation(v) = maybe(v -> v[i], v)
    ss = annotation(msa.ss)
    return Sequence(
        msa.names[i], something(annotation(msa.sqacc), ""), something(annotation(msa.sqdesc), ""),
        row[keep], abc, maybe(ss -> ss[keep], ss), -1,
    )
end

# ---------------------------------------------------------------------------------------
# Guessing the alphabet

"Guess from the first (up to) 4000 residues of the first sequence, without advancing the reader."
function guess_first_alphabet(r::SequenceReader)
    pos, lineno = r.lines.pos, r.lines.lineno
    header = r.format in (:embl, :uniprot) ? embl_header(r) :
        r.format in (:genbank, :ddbj) ? genbank_header(r) : fasta_header!(r)
    isnothing(header) && return nothing
    terminator = UInt8(r.format in (:fasta, :hmmpgmd) ? '>' : '/')
    ct = zeros(Int, 26)
    nres = 0
    for i in r.lines.pos:length(r.lines.data)
        c = r.lines.data[i]
        (c == terminator || nres == 4000) && break
        x = r.inmap[c + 1]
        x == DSQ_ILLEGAL && illegal_character(r, i:i)
        x == DSQ_IGNORED && continue
        nres += 1
        isalphabyte(c) && (ct[upperbyte(c) - UInt8('A') + 1] += 1)
    end
    r.lines.pos, r.lines.lineno = pos, lineno
    return guess_alphabet(ct)
end

# ---------------------------------------------------------------------------------------
# Writing

"""
    write_fasta(io, sq)

Write a [`Sequence`](@ref) to `io` in FASTA format.
"""
function write_fasta(io::IO, sq::Sequence)
    print(io, '>', sq.name)
    isempty(sq.acc) || print(io, ' ', sq.acc)
    isempty(sq.desc) || print(io, ' ', sq.desc)
    print(io, '\n')
    return write_wrapped(io, isnothing(sq.abc) ? sq.residues : textize(sq.abc, sq.residues))
end
