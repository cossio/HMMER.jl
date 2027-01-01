# Reading and writing multiple sequence alignment files (Easel's `esl_msafile_*`).

const MSA_FORMATS = Dict(
    :stockholm => "Stockholm",
    :pfam => "Pfam",
    :a2m => "UCSC A2M",
    :psiblast => "PSI-BLAST",
    :selex => "SELEX",
    :afa => "aligned FASTA",
    :clustal => "Clustal",
    :clustallike => "Clustal-like",
    :phylip => "PHYLIP (interleaved)",
    :phylips => "PHYLIP (sequential)",
)

"Symbol for a format name (case-insensitive), or `nothing` if it isn't in `formats`."
function format_symbol(formats, name)
    fmt = Symbol(lowercase(string(name)))
    return haskey(formats, fmt) ? fmt : nothing
end

"Likewise, but an unknown format is an error; `kind` says what of."
known_format(formats, name, kind) =
    @something format_symbol(formats, name) fail(name, " is not a recognized ", kind, " format")

"Can files of this alignment format hold more than one alignment?"
ismultirecord(format::Symbol) = format in (:stockholm, :pfam, :phylip, :phylips)

# ---------------------------------------------------------------------------------------
# Bytes, lines and tokens. Pieces of a line are ranges of indices into the file's bytes.

isblankbyte(c::UInt8) = c == 0x20 || c == 0x09
isspacebyte(c::UInt8) = c == 0x20 || 0x09 <= c <= 0x0d
isupperbyte(c::UInt8) = 0x41 <= c <= 0x5a
islowerbyte(c::UInt8) = 0x61 <= c <= 0x7a
isalphabyte(c::UInt8) = isupperbyte(c & 0xdf) && c < 0x80
isalnumbyte(c::UInt8) = isalphabyte(c) || 0x30 <= c <= 0x39
isgraphbyte(c::UInt8) = 0x21 <= c <= 0x7e
upperbyte(c::UInt8) = islowerbyte(c) ? c - 0x20 : c
lowerbyte(c::UInt8) = isupperbyte(c) ? c + 0x20 : c

"The path of a file, or `-` for the standard input; or a stream."
const Input = Union{AbstractString, IO}
"How the programs call an input."
input_name(path::AbstractString) = path
input_name(::IO) = "-"

"Contents of a possibly gzipped file, or of the standard input if `path` is `-`. Large files are memory mapped."
function read_file(path::AbstractString)
    path == "-" && return maybe_gunzip(read(stdin))
    isfile(path) || ispath(path) && !isdir(path) || fail("couldn't open ", path, " for reading")
    data = try
        open(io -> filesize(io) > 2^28 ? Mmap.mmap(io) : read(io), path)
    catch e
        e isa SystemError || rethrow()
        fail("couldn't open ", path, " for reading")
    end
    return endswith(path, ".gz") ? gunzip(data) : maybe_gunzip(data)
end
isgzipped(data::Vector{UInt8}) = length(data) > 2 && data[1] == 0x1f && data[2] == 0x8b
isgzipped(path::AbstractString) = isgzipped(open(io -> read(io, 3), path))
maybe_gunzip(data::Vector{UInt8}) = isgzipped(data) ? gunzip(data) : data

mutable struct LineReader
    const data::Vector{UInt8}
    pos::Int      # start of the next line
    lineno::Int   # number of lines read so far
end
LineReader(data::Vector{UInt8}, pos::Int = 1) = LineReader(data, pos, 0)

"Read a line, without its `\\n` or `\\r\\n`; `nothing` at the end of the file."
function nextline!(r::LineReader)
    start = r.pos
    start > length(r.data) && return nothing
    newline = findnext(==(0x0a), r.data, start)
    stop = something(newline, length(r.data) + 1) - 1
    r.pos = stop + 2
    r.lineno += 1
    !isnothing(newline) && stop >= start && r.data[stop] == 0x0d && (stop -= 1)
    return start:stop
end

isblank(data, line) = all(i -> isblankbyte(data[i]), line)

"Read up to the next line that isn't blank."
function nextdata!(r::LineReader)
    line = nextline!(r)
    while !isnothing(line) && isblank(r.data, line)
        line = nextline!(r)
    end
    return line
end

"The value of `f()`, after which the reader goes back to where it was."
function lookahead(f, r::LineReader)
    pos, lineno = r.pos, r.lineno
    value = f()
    r.pos, r.lineno = pos, lineno
    return value
end

"Split off the first whitespace-delimited token: `(token, rest)`, or `nothing` if there is none."
function token(data, line)
    n = last(line)
    i = something(findnext(!isblankbyte, data, first(line)), n + 1)
    i > n && return nothing
    j = i
    while j <= n && !isblankbyte(data[j])
        j += 1
    end
    k = j
    while k <= n && isblankbyte(data[k])
        k += 1
    end
    return i:(j - 1), k:n
end

trimleft(pred, data, line) = (something(findfirst(i -> !pred(data[i]), line), length(line) + 1) - 1 + first(line)):last(line)
trimright(pred, data, line) = first(line):(first(line) - 1 + something(findlast(i -> !pred(data[i]), line), 0))

bytestring(data, r) = String(data[r])
matches(data, r, s::AbstractString) = length(r) == ncodeunits(s) && view(data, r) == codeunits(s)
hasprefix(data, r, s::AbstractString) = length(r) >= ncodeunits(s) && matches(data, first(r) .+ (0:(ncodeunits(s) - 1)), s)
contains_bytes(data, r, s::AbstractString) = !isnothing(findfirst(codeunits(s), view(data, r)))

"Append `data[r]` translated by `inmap` to `row`. Returns `false` if there are illegal characters."
function append_symbols!(row::Vector{UInt8}, inmap::Vector{UInt8}, data::Vector{UInt8}, r::UnitRange{Int})
    checkbounds(data, r)
    n = length(row)
    resize!(row, n + length(r))
    illegal = false
    @inbounds for i in r
        x = inmap[Int(data[i]) + 1]
        row[n + 1] = x
        n += x < 0x80
        illegal |= x == DSQ_ILLEGAL
    end
    resize!(row, n)
    return !illegal
end

"Do the bytes look like a real number to Easel (`esl_mem_IsReal`)?"
function isreal_token(data, r)
    i, stop = first(r), last(r)
    data[i] in (UInt8('-'), UInt8('+')) && (i += 1)
    digits = points = exponents = 0
    for c in view(data, i:stop)
        if 0x30 <= c <= 0x39
            digits += 1
        elseif c == UInt8('.')
            (points > 0 || exponents > 0) && return false
            points += 1
        elseif c in (UInt8('e'), UInt8('E'))
            exponents > 0 && return false
            exponents += 1
        end
    end
    return digits > 0
end
parse_real(data, r) = @ccall strtod(bytestring(data, r)::Cstring, C_NULL::Ptr{Cvoid})::Cdouble

"Parse the start of a token as a C integer (decimal, 0 octal or 0x hex); `nothing` if it isn't one."
function parse_int32(data, r)
    s = bytestring(data, r)
    m = match(r"^(-?)(?:0x([0-9a-fA-F]+)|(0[0-7]*)(?!x)|([0-9]+))", s)
    isnothing(m) && return nothing
    sign, hex, octal, decimal = m.captures
    value = if !isnothing(hex)
        tryparse(Int32, hex; base = 16)
    elseif !isnothing(octal)
        tryparse(Int32, octal; base = 8)
    else
        tryparse(Int32, decimal)
    end
    return isnothing(value) ? nothing : Int(sign == "-" ? -value : value)
end

# ---------------------------------------------------------------------------------------
# The reader

"""
    MSAReader(input; format=nothing, abc=nothing)

Iterate over the alignments ([`MSA`](@ref)) in a file or `IO`, one at a time.

`format` is the name of the file format: `"stockholm"`, `"pfam"`, `"a2m"`, `"psiblast"`,
`"selex"`, `"afa"`, `"clustal"`, `"clustallike"`, `"phylip"` or `"phylips"`. By default it is
detected from the file name and contents.

Sequences are kept as text by default. If `abc` is an [`Alphabet`](@ref) they are digitized,
and with `abc=:guess` the alphabet is guessed first, and is then found in the field `abc`.
"""
struct MSAReader <: RecordReader{MSA}
    lines::LineReader
    source::String              # file name, or an empty string
    format::Symbol
    abc::Union{Alphabet, Nothing}
    inmap::Vector{UInt8}
    namewidth::Int              # width of PHYLIP names
end
MSAReader(path::AbstractString; kws...) = MSAReader(
    try
        read_file(path)
    catch e
        e isa HMMERError ? fail("Alignment input open failed.\n   ", e.msg) : rethrow()
    end, path; kws...,
)
MSAReader(io::IO; kws...) = MSAReader(maybe_gunzip(read(io)), ""; kws...)

function MSAReader(data::Vector{UInt8}, source::AbstractString; format = nothing, abc = nothing)
    from = isempty(source) ? "from an input stream (not a file)" : "file $source"
    openfail(msg, more = "") = fail("Alignment input open failed.\n   ", msg, "\n   while reading ", from, more)
    namewidth = 10
    if isnothing(format)
        guess = guess_msa_format(data, source)
        guess isa String && openfail(guess)
        fmt, namewidth = guess
    else
        fmt = known_format(MSA_FORMATS, format, "alignment file")
    end
    if abc === :guess
        abc = guess_msa_alphabet(data, fmt, namewidth)
        isnothing(abc) && openfail(
            "couldn't guess alphabet (maybe try --dna/--rna/--amino if available)",
            "\n   while parsing for $(MSA_FORMATS[fmt]) format",
        )
    end
    return MSAReader(LineReader(data), source, fmt, abc, msa_inmap(fmt, abc), namewidth)
end

Base.show(io::IO, r::MSAReader) = print(io, "MSAReader(", repr(r.source), ", ", repr(r.format), ")")

"""
    read_msa(input; format=nothing, abc=nothing)

Read the first alignment of a file or `IO`. See [`MSAReader`](@ref) for the arguments.
"""
function read_msa(input; kws...)
    msa = read_next(MSAReader(input; kws...))
    isnothing(msa) && fail("Alignment input appears empty?")
    return msa
end

"""
    read_msas(input; format=nothing, abc=nothing)

Read all alignments of a file or `IO`. See [`MSAReader`](@ref) for the arguments.
"""
read_msas(input; kws...) = collect(MSAReader(input; kws...))

"The first line of the next alignment, after blank lines and comments; `nothing` at the end of the input."
function first_line!(r::MSAReader)
    data = r.lines.data
    iscomment(line) = hasprefix(data, line, "#") && (
        r.format in (:stockholm, :pfam) ? !hasprefix(data, line, "# STOCKHOLM") :
            r.format === :selex && !hasprefix(data, line, "#=")
    )
    line = nextdata!(r.lines)
    while !isnothing(line) && iscomment(line)
        line = nextdata!(r.lines)
    end
    return line
end

has_next(r::MSAReader) = lookahead(() -> !isnothing(first_line!(r)), r.lines)

"Read an alignment; `nothing` at the end of the input."
function read_next(r::MSAReader)
    r.format in (:stockholm, :pfam) && return read_stockholm(r)
    r.format === :a2m && return read_a2m(r)
    r.format === :afa && return read_afa(r)
    r.format === :psiblast && return read_psiblast(r)
    r.format === :selex && return read_selex(r)
    r.format in (:clustal, :clustallike) && return read_clustal(r)
    return read_phylip(r)
end

parsefail(r::MSAReader, msg...) = fail(
    "Alignment input parse error:\n   ", msg..., "\n   while reading ", MSA_FORMATS[r.format],
    isempty(r.source) ? " from an input stream (not a file)" : " file $(r.source)",
    "\n   at or near line ", r.lines.lineno,
)

"Append the sequence characters `line` to `row`."
function append_row!(r::MSAReader, row, line, msg = "one or more invalid sequence characters")
    append_symbols!(row, r.inmap, r.lines.data, line) || parsefail(r, msg)
    return row
end

"The input map of an alignment format: from byte `c` (at `c + 1`) to a residue code or character."
function msa_inmap(format::Symbol, abc::Union{Alphabet, Nothing})
    inmap = fill(DSQ_ILLEGAL, 256)
    set!(chars, x) = foreach(c -> inmap[UInt8(c) + 1] = x, chars)
    keep!(chars) = foreach(c -> inmap[UInt8(c) + 1] = UInt8(c), chars)
    if isnothing(abc)
        if format in (:a2m, :psiblast)
            keep!(['a':'z'; 'A':'Z'; '-'])
        elseif format in (:phylip, :phylips)
            keep!(['a':'z'; 'A':'Z'; '-'; '*'; '?'; '.'])
        else
            keep!('!':'~')
        end
    else
        copyto!(inmap, abc.inmap)
    end
    if format === :a2m
        isnothing(abc) || set!("_*~", DSQ_ILLEGAL)
        set!(" \t.Oo", DSQ_IGNORED)
    elseif format === :afa
        set!(" ", DSQ_IGNORED)
    elseif format === :psiblast
        isnothing(abc) || set!("._*~", DSQ_ILLEGAL)
        set!("Oo", DSQ_ILLEGAL)
    elseif format === :selex
        set!(" ", isnothing(abc) ? UInt8('.') : gapcode(abc))
    elseif format in (:phylip, :phylips)
        if !isnothing(abc)
            set!("?", missingcode(abc))
            set!("~_", DSQ_ILLEGAL)
            isnucleic(abc) && set!("O", gapcode(abc))
        end
        set!(" \t0123456789", DSQ_IGNORED)
    end
    return inmap
end

# ---------------------------------------------------------------------------------------
# Guessing the format

const MSA_SUFFIXES = Dict(
    ".sto" => :stockholm, ".sth" => :stockholm, ".stk" => :stockholm,
    ".afa" => :afa, ".afasta" => :afa, ".pfam" => :pfam, ".a2m" => :a2m,
    ".slx" => :selex, ".selex" => :selex, ".pb" => :psiblast,
    ".ph" => :phylip, ".phy" => :phylip, ".phyi" => :phylip, ".phys" => :phylips,
)

"`(format, namewidth)`, or an error message."
function guess_msa_format(data::Vector{UInt8}, source::AbstractString)
    suffix = get(MSA_SUFFIXES, last(splitext(endswith(source, ".gz") ? chop(source; tail = 3) : source)), nothing)
    line = nextdata!(LineReader(data))
    isnothing(line) && return "can't guess alignment input format: empty file/no data"
    if hasprefix(data, line, "# STOCKHOLM")
        return suffix === :pfam ? :pfam : :stockholm, 10
    elseif hasprefix(data, line, ">")
        return suffix === :a2m ? :a2m : :afa, 10
    elseif hasprefix(data, line, "CLUSTAL")
        return :clustal, 10
    elseif contains_bytes(data, line, "multiple sequence alignment")
        return :clustallike, 10
    elseif occursin(r"^[ \t]*[0-9]+[ \t]+[0-9]+(?:[ \t]|$)", bytestring(data, line))
        return suffix in (:phylip, :phylips) ? (suffix, 10) : guess_phylip_format(data)
    elseif suffix === :selex
        return :selex, 10
    elseif looks_like_selex(data)
        return suffix === :psiblast ? :psiblast : :selex, 10
    end
    return "couldn't guess alignment input format - doesn't even look like selex"
end

"Are there blocks of `<name> <sequence>` lines? Only the first three blocks are checked."
function looks_like_selex(data::Vector{UInt8})
    r = LineReader(data)
    nblocks = nseq = block_nseq = width = 0
    firstname = 1:0
    while (line = nextline!(r)) !== nothing
        any(tag -> hasprefix(data, line, tag), ("#=RF", "#=CS", "#=SS", "#=SA")) && return true
        hasprefix(data, line, "#") && continue
        if isblank(data, line)
            block_nseq > 0 && block_nseq != nseq && return false
            nblocks += nseq > 0
            nblocks >= 3 && return true
            block_nseq = nseq
            nseq = width = 0
            continue
        end
        name, rest = token(data, line)
        if nseq == 0
            nblocks == 0 && (firstname = name)
            view(data, name) == view(data, firstname) || return false
        end
        t = token(data, rest)
        isnothing(t) && return false
        seq, rest = t
        width > 0 && length(seq) != width && return false
        width = length(seq)
        isempty(rest) || return false
        nseq += 1
    end
    return nblocks + (nseq > 0) > 0
end

# PHYLIP files are either interleaved or sequential, with names of a fixed but unknown width.

isphylip(c::UInt8) = isupperbyte(c) || c in codeunits("-*?.")

"Read the `<nseq> <alen>` header: `(nseq, alen, first data line)`, or `nothing`."
function phylip_header!(r::LineReader)
    line = nextdata!(r)
    isnothing(line) && return nothing
    tok, rest = token(r.data, line)
    nseq = parse_int32(r.data, tok)
    t = token(r.data, rest)
    alen = isnothing(t) ? nothing : parse_int32(r.data, first(t))
    line = nextdata!(r)
    (isnothing(nseq) || isnothing(alen) || isnothing(line) || nseq < 1) && return nothing
    return nseq, alen, line
end

function guess_phylip_format(data::Vector{UInt8})
    interleaved = check_interleaved(LineReader(data))
    isnothing(interleaved) || interleaved[1] > 1 || return :phylip, interleaved[2]
    width = check_sequential(LineReader(data), 10) ? 10 : check_sequential(LineReader(data))
    if !isnothing(interleaved)
        isnothing(width) || return "can't guess format: it's consistent w/ both phylip, phylips."
        return :phylip, interleaved[2]
    end
    isnothing(width) && return "format unrecognized, though it looks phylip-like"
    return :phylips, width
end

"`(number of blocks, name width)` if the file is consistent with interleaved PHYLIP."
function check_interleaved(r::LineReader)
    data = r.data
    header = phylip_header!(r)
    isnothing(header) && return nothing
    nseq, alen, line = header
    # per column: '?' unseen, 'x' residues, '.' spaces, 'o' other or a mixture (in names)
    codes = first_codes = UInt8[]
    nblocks = nres1 = nres2 = 0
    while !isnothing(line)
        codes = fill(UInt8('?'), length(line))
        for _ in 1:nseq
            isnothing(line) && return nothing
            collate_columns!(codes, view(data, line)) || return nothing
            line = nextline!(r)
        end
        if nblocks == 0
            first_codes = codes
            nres1 = count(!=(UInt8('.')), view(codes, 11:length(codes)))
        else
            UInt8('n') in codes && return nothing
            nres2 += count(==(UInt8('x')), codes)
        end
        nblocks += 1
        nres1 + nres2 == alen && return nblocks, 10
        while !isnothing(line) && all(==(0x09), view(data, line))
            line = nextline!(r)
        end
    end
    # the residues on the right of the first block must start right after the names
    remaining = alen - nres2
    remaining > 0 || return nothing
    c = length(first_codes)
    while remaining > 0 && c > 0
        remaining -= first_codes[c] == UInt8('x')
        c -= 1
    end
    remaining > 0 && return nothing
    width = something(findlast(!=(UInt8('.')), view(first_codes, 1:c)), 0)
    return nblocks, width <= 10 <= c ? 10 : width
end

function collate_columns!(codes::Vector{UInt8}, line)
    for (i, c) in enumerate(line)
        if i > length(codes)
            isphylip(c) && return false
        elseif isphylip(c)
            codes[i] == UInt8('?') && (codes[i] = UInt8('x'))
            codes[i] == UInt8('.') && (codes[i] = UInt8('n'))
        elseif c == 0x20
            codes[i] == UInt8('x') && (codes[i] = UInt8('n'))
            codes[i] == UInt8('?') && (codes[i] = UInt8('.'))
        elseif isgraphbyte(c)
            codes[i] == UInt8('x') ? (codes[i] = UInt8('n')) :
                codes[i] in codeunits("?.") && (codes[i] = UInt8('o'))
        else
            return false
        end
    end
    return true
end

"Is the file consistent with sequential PHYLIP with this name width?"
function check_sequential(r::LineReader, namewidth::Int)
    header = phylip_header!(r)
    isnothing(header) && return false
    nseq, alen, line = header
    for _ in 1:nseq
        nres = 0
        while nres < alen
            isnothing(line) && return false
            # like Easel, skip the name on all lines: this only accepts sequences on a single line
            nres += count(isphylip, view(r.data, (first(line) + namewidth):last(line)))
            line = nextline!(r)
        end
        nres == alen || return false
        while !isnothing(line) && all(==(0x09), view(r.data, line))
            line = nextline!(r)
        end
    end
    return true
end

"The name width that makes the file consistent with sequential PHYLIP, or `nothing`."
function check_sequential(r::LineReader)
    data = r.data
    header = phylip_header!(r)
    isnothing(header) && return nothing
    nseq, alen, line = header
    lines = [line]
    while (line = nextdata!(r)) !== nothing
        push!(lines, line)
    end
    perseq, extra = divrem(length(lines), nseq)
    extra == 0 || return nothing
    residues(l) = count(isphylip, view(data, l))
    first_nres = alen - sum(residues, lines[2:perseq]; init = 0)
    # the first residue is the one with `first_nres` residues from there to the end of the line
    name_line = lines[1]
    nres = 0
    width = nothing
    for i in reverse(eachindex(name_line))
        isphylip(data[name_line[i]]) || (first_nres == 0 && (width = i - 1); continue)
        nres += 1
        nres == first_nres && (width = i - 1; break)
    end
    isnothing(width) && return nothing
    blank_name(l) = all(i -> i > length(data) || isspacebyte(data[i]), first(l) .+ (0:(width - 1)))
    blank_name(lines[perseq]) && return nothing
    for j in 1:(min(nseq, 100) - 1)
        l = lines[j * perseq + 1]
        length(l) > width && isphylip(data[l[width + 1]]) || return nothing
        blank_name(l) && return nothing
        nres = residues(l[(width + 1):end]) + sum(residues, lines[(j * perseq + 2):((j + 1) * perseq)]; init = 0)
        nres == alen || return nothing
    end
    return width
end

# ---------------------------------------------------------------------------------------
# Guessing the alphabet

"Guess from the sequence lines at the start of the file; `nothing` if undecidable."
function guess_msa_alphabet(data::Vector{UInt8}, format::Symbol, namewidth::Int)
    r = LineReader(data)
    format in (:clustal, :clustallike, :phylip, :phylips) && nextdata!(r) # header
    ct = zeros(Int, 26)
    nres = 0
    thresholds = [500, 5000, 50000]
    while (line = nextdata!(r)) !== nothing
        if format in (:a2m, :afa)
            line = trimleft(isspacebyte, data, line)
            hasprefix(data, line, ">") && continue
        elseif format in (:phylip, :phylips)
            line = line[(min(namewidth, length(line)) + 1):end]
        else
            tok, line = token(data, line)
            format in (:stockholm, :pfam, :selex) && data[first(tok)] == UInt8('#') && continue
        end
        nres = count_letters!(ct, view(data, line), nres, typemax(Int))
        if !isempty(thresholds) && nres > first(thresholds)
            abc = guess_alphabet(ct)
            isnothing(abc) || return abc
            popfirst!(thresholds)
        end
    end
    return guess_alphabet(ct)
end

# ---------------------------------------------------------------------------------------
# Stockholm and Pfam

const GF_CUTOFFS = Dict("TC" => 1, "GA" => 3, "NC" => 5) # index of the first of two in `cutoffs`
const GC_FIELDS = Dict("SS_cons" => :ss_cons, "SA_cons" => :sa_cons, "PP_cons" => :pp_cons, "RF" => :rf, "MM" => :mm)
const GR_FIELDS = Dict("SS" => :ss, "SA" => :sa, "PP" => :pp)

# The lines of the first block, which all other blocks must repeat, and the current position.
Base.@kwdef mutable struct StockholmBlocks
    index::Dict{String, Int} = Dict{String, Int}()              # sequence number of a name
    layout::Vector{Tuple{String, Int}} = Tuple{String, Int}[]   # (kind of line, sequence number)
    nblocks::Int = 0       # blocks completed
    alen::Int = 0          # columns in them
    in_block::Bool = false
    line::Int = 0          # lines in this block so far
    next::Int = 1          # sequence number expected next
    nseq::Int = 0          # sequence lines in this block so far
    width::Int = 0         # columns in this block
end

function read_stockholm(r::MSAReader)
    data = r.lines.data
    line = first_line!(r)
    isnothing(line) && return nothing
    hasprefix(data, line, "# STOCKHOLM 1.") || parsefail(r, "missing Stockholm header")

    msa = MSA(Vector{UInt8}[], String[], r.abc)
    b = StockholmBlocks()
    while true
        line = nextline!(r.lines)
        isnothing(line) && parsefail(r, "missing // terminator after MSA")
        line = trimleft(isblankbyte, data, line)
        if isempty(line) || hasprefix(data, line, "//")
            b.in_block && end_block!(r, b, msa)
            isempty(line) || break
        elseif data[first(line)] != UInt8('#')
            parse_sequence_line!(r, b, msa, line)
        elseif hasprefix(data, line, "#=GF")
            parse_gf!(r, msa, line)
        elseif hasprefix(data, line, "#=GS")
            parse_gs!(r, b, msa, line)
        elseif hasprefix(data, line, "#=GC")
            parse_gc!(r, b, msa, line)
        elseif hasprefix(data, line, "#=GR")
            parse_gr!(r, b, msa, line)
        elseif matches(data, line, "# STOCKHOLM 1.0")
            parsefail(r, "two # STOCKHOLM 1.0 headers in a row?")
        else
            push!(msa.comments, bytestring(data, trimleft(isspacebyte, data, line[2:end])))
        end
    end
    b.nblocks == 0 && parsefail(r, "no alignment data followed Stockholm header")
    msa.alen = b.alen
    all(row -> length(row) == b.alen, msa.rows) ||
        parsefail(r, "number of seqs in block did not match number annotated by #=GS lines")
    if msa.has_weights
        i = findfirst(==(-1), msa.weights)
        isnothing(i) || parsefail(r, "stockholm record ended without a weight for ", msa.names[i])
    else
        fill!(msa.weights, 1)
    end
    persequence = Any[msa.sqacc, msa.sqdesc, msa.ss, msa.sa, msa.pp, last.(msa.gs)..., last.(msa.gr)...]
    foreach(v -> isnothing(v) || pad_entries!(v, nseq(msa)), persequence)
    return msa
end

function pad_entries!(v::Vector, n::Int)
    while length(v) < n
        push!(v, nothing)
    end
    return v
end

function end_block!(r::MSAReader, b::StockholmBlocks, msa::MSA)
    if b.nblocks > 0
        b.nseq == nseq(msa) || parsefail(r, "number of seqs in block did not match number in earlier block(s)")
        b.line == length(b.layout) || parsefail(r, "unexpected number of lines in alignment block")
    elseif b.nseq < nseq(msa)
        parsefail(r, "number of seqs in block did not match number annotated by #=GS lines")
    end
    b.alen += b.width
    b.nblocks += 1
    b.in_block = false
    b.line = b.nseq = b.width = 0
    b.next = 1
    return nothing
end

"Sequence number of `name`, which is added to the alignment if it is new."
function sequence_number!(b::StockholmBlocks, msa::MSA, data, name)
    b.next <= nseq(msa) && matches(data, name, msa.names[b.next]) && return b.next
    s = bytestring(data, name)
    return get!(b.index, s) do
        push!(msa.names, s)
        push!(msa.rows, UInt8[])
        push!(msa.weights, -1)
        nseq(msa)
    end
end

"The next two tokens of a line of annotation, after checking its `#=G?` tag."
function annotation_token(r::MSAReader, line, missing_msg)
    t = token(r.lines.data, line)
    isnothing(t) && parsefail(r, missing_msg)
    return t
end
function annotation_start(r::MSAReader, line)
    tag, rest = token(r.lines.data, line)
    length(tag) == 4 || parsefail(r, "faux ", bytestring(r.lines.data, line[1:4]), " line?")
    return rest
end

function parse_gf!(r::MSAReader, msa::MSA, line)
    data = r.lines.data
    tag, rest = annotation_token(r, annotation_start(r, line), "#=GF line is missing <tag>, annotation")
    tag = bytestring(data, tag)
    if tag == "ID" || tag == "AC"
        what = tag == "ID" ? "name" : "accession"
        value, extra = annotation_token(r, rest, "No $what found on #=GF $tag line")
        isempty(extra) || parsefail(r, "#=GF $tag line should have only one $what (no whitespace allowed)")
        setproperty!(msa, tag == "ID" ? :name : :acc, bytestring(data, value))
    elseif tag == "DE"
        msa.desc = bytestring(data, rest)
    elseif tag == "AU"
        msa.author = bytestring(data, rest)
    elseif haskey(GF_CUTOFFS, tag)
        value, rest = annotation_token(r, rest, "No $tag threshold value found on #=GF $tag line")
        for i in 1:2
            if !(i == 1 && tag == "NC" && matches(data, value, "undefined"))
                isreal_token(data, value) || parsefail(r, "Expected a real number for $tag$i value on #=GF $tag line")
                msa.cutoffs[GF_CUTOFFS[tag] + i - 1] = parse_real(data, value)
            end
            t = token(data, rest)
            isnothing(t) && break
            value, rest = t
        end
    else
        push!(msa.gf, tag => bytestring(data, rest))
    end
    return nothing
end

function parse_gs!(r::MSAReader, b::StockholmBlocks, msa::MSA, line)
    data = r.lines.data
    name, rest = annotation_token(r, annotation_start(r, line), "#=GS line missing <seqname>, <tag>, annotation")
    tag, rest = annotation_token(r, rest, "#=GS line missing <tag>, annotation")
    tag = bytestring(data, tag)
    i = sequence_number!(b, msa, data, name)
    single_value(what, repeated, plural) = begin
        value, extra = annotation_token(r, rest, "no $what found on #=GS <seqname> $tag line")
        repeated && parsefail(r, "sequence has more than one #=GS <seqname> $tag $plural")
        isempty(extra) || parsefail(r, "#=GS <seqname> $tag line should have only one field, the ", split(what)[1])
        value
    end
    if tag == "WT"
        value = single_value("weight value", msa.weights[i] != -1, "line")
        isreal_token(data, value) || parsefail(r, "value on #=GS <seqname> WT line isn't a real number")
        msa.weights[i] = parse_real(data, value)
        msa.has_weights = true
    elseif tag == "AC"
        isnothing(msa.sqacc) && (msa.sqacc = [])
        pad_entries!(msa.sqacc, i)
        msa.sqacc[i] = bytestring(data, single_value("accession", !isnothing(msa.sqacc[i]), "accession line"))
    elseif tag == "DE"
        isnothing(msa.sqdesc) && (msa.sqdesc = [])
        pad_entries!(msa.sqdesc, i)
        isnothing(msa.sqdesc[i]) || parsefail(r, "sequence has more than one #=GS <seqname> DE accession line")
        msa.sqdesc[i] = bytestring(data, rest)
    else
        values = pad_entries!(tagged!(() -> Union{String, Nothing}[], msa.gs, tag), i)
        value = bytestring(data, rest)
        values[i] = isnothing(values[i]) ? value : string(values[i], '\n', value)
    end
    b.next = i + 1
    return nothing
end

"The value for `tag` in a list of pairs, which is added if it is new."
function tagged!(new, pairs, tag::String)
    k = findfirst(p -> first(p) == tag, pairs)
    isnothing(k) || return last(pairs[k])
    push!(pairs, tag => new())
    return last(last(pairs))
end

"Check that a line repeats those of the earlier blocks, and return its sequence number."
function check_layout(r::MSAReader, b::StockholmBlocks, msa::MSA, kind, what, name, toomany, unexpected_name)
    b.line < length(b.layout) || parsefail(r, toomany)
    expected, i = b.layout[b.line + 1]
    kind == expected || parsefail(r, "unexpected ", what, "; earlier block(s) in different order?")
    isnothing(name) || matches(r.lines.data, name, msa.names[i]) ||
        parsefail(r, unexpected_name(bytestring(r.lines.data, name), msa.names[i]))
    return i
end

"Append an aligned annotation line to `annotation`."
function append_annotation!(r::MSAReader, b::StockholmBlocks, annotation, text, what)
    length(annotation) == b.alen || parsefail(r, "more than one ", what, " line in block")
    append!(annotation, view(r.lines.data, text))
    b.line > 0 && length(text) != b.width && parsefail(r, "unexpected # of aligned annotation in ", what, " line")
    return end_line!(b, length(text))
end
function end_line!(b::StockholmBlocks, width::Int)
    b.width = width
    b.in_block = true
    b.line += 1
    return nothing
end

function parse_gc!(r::MSAReader, b::StockholmBlocks, msa::MSA, line)
    data = r.lines.data
    tag, text = annotation_token(r, annotation_start(r, line), "#=GC line missing <tag>, annotation")
    text = trimright(isblankbyte, data, text)
    isempty(text) && parsefail(r, "#=GC line missing annotation?")
    tag = bytestring(data, tag)
    field = get(GC_FIELDS, tag, nothing)
    kind = isnothing(field) ? "#=GC" : "#=GC $tag"
    if b.nblocks == 0
        push!(b.layout, (kind, 0))
    else
        what = isnothing(field) ? "#=GC line" : kind
        check_layout(r, b, msa, kind, what, nothing, "unexpected $what; earlier block(s) in different order?", nothing)
    end
    if isnothing(field)
        annotation = tagged!(() -> UInt8[], msa.gc, tag)
    else
        isnothing(getproperty(msa, field)) && setproperty!(msa, field, UInt8[])
        annotation = getproperty(msa, field)
    end
    return append_annotation!(r, b, annotation, text, "#=GC $tag")
end

function parse_gr!(r::MSAReader, b::StockholmBlocks, msa::MSA, line)
    data = r.lines.data
    name, rest = annotation_token(r, annotation_start(r, line), "#=GR line missing <seqname>, <tag>, annotation")
    tag, text = annotation_token(r, rest, "#=GR line missing <tag>, annotation")
    text = trimright(isblankbyte, data, text)
    isempty(text) && parsefail(r, "#=GR line missing annotation?")
    tag = bytestring(data, tag)
    field = get(GR_FIELDS, tag, nothing)
    kind = isnothing(field) ? "#=GR" : "#=GR $tag"
    if b.nblocks == 0
        previous = b.next - 1
        i = previous >= 1 && matches(data, name, msa.names[previous]) ? previous : sequence_number!(b, msa, data, name)
        push!(b.layout, (kind, i))
    else
        i = check_layout(
            r, b, msa, kind, isnothing(field) ? "#=GR line" : "#=GR <seqname> $tag", name,
            "more lines than expected in this alignment block; earlier blocks had fewer",
            (saw, expected) -> "unexpected seqname $saw; expected $expected from prev blocks",
        )
    end
    if isnothing(field)
        annotations = tagged!(() -> OptAnnotation[], msa.gr, tag)
    else
        isnothing(getproperty(msa, field)) && setproperty!(msa, field, OptAnnotation[])
        annotations = getproperty(msa, field)
    end
    pad_entries!(annotations, i)
    isnothing(annotations[i]) && (annotations[i] = UInt8[])
    return append_annotation!(r, b, annotations[i], text, "#=GR $(msa.names[i]) $tag")
end

function parse_sequence_line!(r::MSAReader, b::StockholmBlocks, msa::MSA, line)
    data = r.lines.data
    name, text = token(data, line)
    text = trimright(isblankbyte, data, text)
    isempty(text) && parsefail(r, "sequence line with no sequence?")
    if b.nblocks == 0
        i = sequence_number!(b, msa, data, name)
        push!(b.layout, ("seq", i))
    else
        i = check_layout(
            r, b, msa, "seq", "seq line", name, "more lines than expected; earlier blocks had fewer",
            (saw, expected) -> "unexpected seq name $saw; expected $expected from prev block order",
        )
    end
    row = msa.rows[i]
    length(row) == b.alen || parsefail(r, "duplicate seq name ", msa.names[i])
    append_row!(r, row, text, "invalid sequence character(s) on line")
    b.line > 0 && length(text) != b.width && parsefail(r, "unexpected number of aligned residues parsed on line")
    b.nseq += 1
    b.next = i + 1
    return end_line!(b, length(text))
end

# ---------------------------------------------------------------------------------------
# A2M and aligned FASTA

"Name and description of a `>` line; `nothing` if it isn't one, or has no name."
function fasta_header(data, line)
    line = trimleft(isspacebyte, data, line)
    hasprefix(data, line, ">") || return nothing
    t = token(data, line[2:end])
    isnothing(t) && return nothing
    name, desc = t
    return bytestring(data, name), isempty(desc) ? nothing : bytestring(data, desc)
end

"""
Read `>name description` records, calling `f(line)` on their sequence lines and `done()` at
the end of each. Returns names and descriptions, or `nothing` at the end of the file.
"""
function read_fasta_records(f, done, r::MSAReader, what::String)
    data = r.lines.data
    line = first_line!(r)
    isnothing(line) && return nothing
    names = String[]
    descs = Union{String, Nothing}[]
    while !isnothing(line)
        header = fasta_header(data, line)
        if isnothing(header)
            starts = hasprefix(data, trimleft(isspacebyte, data, line), ">")
            parsefail(r, starts ? "no name found for $what record" : "expected $what name/desc line starting with >")
        end
        push!(names, header[1])
        push!(descs, header[2])
        while (line = nextline!(r.lines)) !== nothing
            line = trimleft(isspacebyte, data, line)
            isempty(line) && continue
            data[first(line)] == UInt8('>') && break
            f(line)
        end
        done(names)
    end
    return names, all(isnothing, descs) ? nothing : descs
end

function read_afa(r::MSAReader)
    rows = Vector{UInt8}[]
    row = UInt8[]
    function done(names)
        isempty(row) && parsefail(r, "sequence ", names[end], " has alen 0")
        push!(rows, row)
        length(row) == length(rows[1]) ||
            parsefail(r, "sequence ", names[end], " has alen ", length(row), "; expected ", length(rows[1]))
        row = UInt8[]
        return nothing
    end
    records = read_fasta_records(line -> append_row!(r, row, line), done, r, "aligned FASTA")
    isnothing(records) && return nothing
    names, descs = records
    msa = MSA(rows, names, r.abc)
    msa.sqdesc = descs
    return msa
end

# In A2M, consensus columns are upper case or `-`, and insertions are lower case; `.` is optional.
function read_a2m(r::MSAReader)
    data = r.lines.data
    seqs = Vector{UInt8}[]           # residues and deletions
    consensus = BitVector[]          # which of them are in consensus columns
    ninserts = Int[]                 # maximum number of insertions before each consensus column, and at the end
    seq, iscons = UInt8[], BitVector()
    inserts = [0]
    function done(names)
        isempty(seqs) && append!(ninserts, zeros(Int, length(inserts)))
        length(inserts) == length(ninserts) || parsefail(
            r, "unexpected # of consensus residues, didn't match previous seq(s). (Do you have an O residue?)",
        )
        isempty(seq) && isnothing(r.abc) && parsefail(r, "sequence ", names[end], " has no residues")
        ninserts .= max.(ninserts, inserts)
        push!(seqs, seq)
        push!(consensus, iscons)
        seq, iscons, inserts = UInt8[], BitVector(), [0]
        return nothing
    end
    records = read_fasta_records(done, r, "A2M") do line
        append_row!(r, seq, line)
        for i in line
            c = data[i]
            (c == UInt8('O') || c == UInt8('o')) && continue
            if isupperbyte(c) || c == UInt8('-')
                push!(iscons, true)
                push!(inserts, 0)
            elseif islowerbyte(c)
                push!(iscons, false)
                inserts[end] += 1
            end
        end
        !isempty(seqs) && length(inserts) > length(ninserts) &&
            parsefail(r, "unexpected # of consensus residues, didn't match previous seq(s)")
    end
    isnothing(records) && return nothing
    names, descs = records

    # pad insertions with gaps on the right, to align them
    gap = isnothing(r.abc) ? UInt8('.') : gapcode(r.abc)
    alen = sum(ninserts) + length(ninserts) - 1
    rows = map(seqs, consensus) do seq, iscons
        row = fill(gap, alen)
        col = 0        # last column written
        k = 1          # current group of insertions, which ends at column `stop`
        stop = ninserts[1]
        for (x, c) in zip(seq, iscons)
            if c
                col = stop + 1
                k += 1
                stop = col + ninserts[k]
            else
                col += 1
            end
            row[col] = x
        end
        row
    end
    msa = MSA(rows, names, r.abc)
    msa.sqdesc = descs
    msa.rf = reduce(vcat, (vcat(fill(UInt8('.'), n), UInt8('x')) for n in ninserts))[1:(end - 1)]
    return msa
end

# ---------------------------------------------------------------------------------------
# Clustal and PSI-BLAST

"""
Read one block of `<name> <sequence>` lines, checking that they line up and that the names are
the same as in the first block. Continues while `inblock(line)`, and returns the line after.
"""
function read_name_seq_block!(inblock, r::MSAReader, msa::MSA, line; tokens::Bool, rf = nothing)
    data = r.lines.data
    firstblock = nseq(msa) == 0
    alen = msa.alen
    idx = start = width = 0
    while true
        idx += 1
        text = trimleft(isspacebyte, data, line)
        gap = findfirst(i -> isspacebyte(data[i]), text)
        isnothing(gap) && parsefail(r, "invalid alignment line")
        name = text[1:(gap - 1)]
        seq = trimleft(isspacebyte, data, text[gap:end])
        isempty(seq) && parsefail(r, "invalid alignment line")
        seq = trimright(isspacebyte, data, seq)
        if tokens # anything after the sequence is ignored (coordinates)
            gap = findfirst(i -> isspacebyte(data[i]), seq)
            isnothing(gap) || (seq = seq[1:(gap - 1)])
        end
        if idx == 1
            start, width = first(seq) - first(line), length(seq)
        else
            first(seq) - first(line) == start || parsefail(r, "sequence start is misaligned")
            length(seq) == width || parsefail(r, "sequence end is misaligned")
        end
        isnothing(rf) || update_reference!(r, rf, alen, seq)
        if firstblock
            push!(msa.names, bytestring(data, name))
            push!(msa.rows, UInt8[])
            push!(msa.weights, 1)
        elseif idx > nseq(msa)
            parsefail(r, "last block didn't contain same # of seqs as earlier blocks")
        elseif !matches(data, name, msa.names[idx])
            parsefail(r, "expected sequence ", msa.names[idx], " on this line, but saw ", bytestring(data, name))
        end
        append_row!(r, msa.rows[idx], seq)
        length(msa.rows[idx]) == alen + width || parsefail(r, "unexpected number of seq characters")
        line = nextline!(r.lines)
        inblock(line) || break
    end
    idx == nseq(msa) || parsefail(r, "last block didn't contain same # of seqs as earlier blocks")
    msa.alen += width
    return line
end

function read_clustal(r::MSAReader)
    data = r.lines.data
    line = first_line!(r)
    isnothing(line) && return nothing
    tok, rest = token(data, line)
    (r.format === :clustal && !hasprefix(data, tok, "CLUSTAL") || !contains_bytes(data, rest, "alignment")) &&
        parsefail(r, "missing CLUSTAL header")
    line = nextdata!(r.lines)
    isnothing(line) && parsefail(r, "no alignment data following header")
    msa = MSA(Vector{UInt8}[], String[], r.abc)
    while !isnothing(line)
        read_name_seq_block!(r, msa, line; tokens = true) do line
            isnothing(line) && parsefail(r, "alignment block did not end with consensus line")
            any(i -> data[i] ∉ codeunits(" .:*"), line)
        end
        line = nextdata!(r.lines)
    end
    return msa
end

function read_psiblast(r::MSAReader)
    line = first_line!(r)
    isnothing(line) && return nothing
    msa = MSA(Vector{UInt8}[], String[], r.abc)
    msa.rf = rf = UInt8[]
    while !isnothing(line)
        line = read_name_seq_block!(r, msa, line; tokens = false, rf) do line
            !isnothing(line) && !isblank(r.lines.data, line)
        end
        isnothing(line) || (line = nextdata!(r.lines))
    end
    return msa
end

"Upper case residues are in consensus columns, and lower case ones in insertions."
function update_reference!(r::MSAReader, rf::Vector{UInt8}, alen::Int, seq)
    length(rf) == alen && append!(rf, fill(UInt8('-'), length(seq)))
    for (pos, i) in enumerate(seq)
        c = r.lines.data[i]
        if isupperbyte(c)
            rf[alen + pos] == UInt8('.') && parsefail(r, "unexpected upper case residue (#", pos, " on line)")
            rf[alen + pos] = UInt8('x')
        elseif islowerbyte(c)
            rf[alen + pos] == UInt8('x') && parsefail(r, "unexpected lower case residue (#", pos, " on line)")
            rf[alen + pos] = UInt8('.')
        end
    end
    return rf
end

# ---------------------------------------------------------------------------------------
# SELEX

const SELEX_TAGS = ("#=RF", "#=MM", "#=CS", "#=SS", "#=SA")

"Lines of the next block, as `(kind, range, line number)`; empty at the end of the file."
function read_selex_block!(r::MSAReader)
    data = r.lines.data
    iscomment(line) = hasprefix(data, line, "#") && !hasprefix(data, line, "#=")
    block = Tuple{String, UnitRange{Int}, Int}[]
    line = first_line!(r)
    while !isnothing(line) && !isblank(data, line)
        k = findfirst(tag -> hasprefix(data, line, tag), SELEX_TAGS)
        iscomment(line) || push!(block, (isnothing(k) ? "seq" : SELEX_TAGS[k], line, r.lines.lineno))
        line = nextline!(r.lines)
    end
    return block
end

function read_selex(r::MSAReader)
    data = r.lines.data
    block = read_selex_block!(r)
    isempty(block) && return nothing
    layout = first.(block)
    check_selex_layout(r, block)
    msa = MSA(Vector{UInt8}[], String[], r.abc)
    "#=SS" in layout && (msa.ss = [])
    "#=SA" in layout && (msa.sa = [])
    while !isempty(block)
        length(block) == length(layout) ||
            parsefail(r, "expected ", length(layout), " lines in block, saw ", length(block))
        for ((kind, _, lineno), expected) in zip(block, layout)
            kind == expected && continue
            r.lines.lineno = lineno
            parsefail(r, kind == "seq" ? "sequence" : kind, " line isn't in expected order in block")
        end
        append_selex_block!(r, msa, block)
        block = read_selex_block!(r)
    end
    all(isempty, msa.rows) && parsefail(r, "alignment has no columns")
    return msa
end

function check_selex_layout(r::MSAReader, block)
    seen = Dict{String, Int}()
    for (kind, _, lineno) in block
        n = seen[kind] = get(seen, kind, 0) + 1
        msg = nothing
        if kind == "seq"
            seen["#=SS"] = seen["#=SA"] = 0
        elseif kind in ("#=SS", "#=SA")
            haskey(seen, "seq") || (msg = "$kind must follow a sequence")
            n > 1 && (msg = "Too many $kind lines for seq")
        elseif n > 1 && kind != "#=MM"
            msg = "Too many $kind lines for block"
        end
        isnothing(msg) && continue
        r.lines.lineno = lineno
        parsefail(r, msg)
    end
    return nothing
end

function append_selex_block!(r::MSAReader, msa::MSA, block)
    data = r.lines.data
    # Text can start and end anywhere, and spaces are gaps. Columns are 0-based, with -1 for none.
    texts = map(block) do (_, line, _)
        _, text = token(data, line)
        start = isempty(text) ? -1 : first(text) - first(line)
        stop = last(trimright(isspacebyte, data, line)) - first(line)
        start, stop < start ? -1 : stop
    end
    leftmost, rightmost = texts[1]
    for (start, stop) in texts[2:end]
        start == -1 || (leftmost = min(leftmost, start))
        stop == -1 || (rightmost = max(rightmost, stop))
    end
    nadd = rightmost - leftmost + 1
    alen = msa.alen
    firstblock = nseq(msa) == 0
    i = 0
    for ((kind, line, lineno), (start, stop)) in zip(block, texts)
        r.lines.lineno, last_lineno = lineno, r.lines.lineno
        nleft, text = start == -1 ? (nadd, 1:0) : (start - leftmost, first(line) .+ (start:stop))
        gap = UInt8('.')
        if kind == "seq"
            i += 1
            name, _ = token(data, line)
            if firstblock
                push!(msa.names, bytestring(data, name))
                push!(msa.rows, UInt8[])
                push!(msa.weights, 1)
                isnothing(msa.ss) || push!(msa.ss, nothing)
                isnothing(msa.sa) || push!(msa.sa, nothing)
            elseif !matches(data, name, msa.names[i])
                parsefail(r, "expected sequence ", msa.names[i], " at this line of block")
            end
            isnothing(r.abc) || (gap = gapcode(r.abc))
            row = msa.rows[i]
        elseif kind in ("#=SS", "#=SA")
            annotations = kind == "#=SS" ? msa.ss : msa.sa
            isnothing(annotations[i]) && (annotations[i] = UInt8[])
            row = annotations[i]
        else
            field = kind == "#=RF" ? :rf : kind == "#=MM" ? :mm : :ss_cons
            isnothing(getproperty(msa, field)) && setproperty!(msa, field, UInt8[])
            row = resize!(getproperty(msa, field), alen) # a repeated #=MM line replaces the first
        end
        append!(row, fill(gap, nleft))
        if kind == "seq"
            append_row!(r, row, text, "illegal residue(s) in $(isnothing(r.abc) ? "input" : "sequence") line")
        else
            append!(row, view(data, text))
        end
        append!(row, fill(gap, alen + nadd - length(row)))
        r.lines.lineno = last_lineno
    end
    msa.alen += nadd
    return msa
end

# ---------------------------------------------------------------------------------------
# PHYLIP

function read_phylip(r::MSAReader)
    data = r.lines.data
    line = first_line!(r)
    isnothing(line) && return nothing
    header = "first PHYLIP line should be <nseq> <alen>: "
    tok, rest = token(data, line)
    nseq = parse_int32(data, tok)
    isnothing(nseq) && parsefail(r, header, "first field isn't an integer")
    t = token(data, rest)
    isnothing(t) && parsefail(r, header, "only one field found")
    alen = parse_int32(data, first(t))
    isnothing(alen) && parsefail(r, header, "second field isn't an integer")
    nseq > 0 || parsefail(r, header, "there are no sequences")
    line = nextdata!(r.lines)
    isnothing(line) && parsefail(r, "no alignment data following PHYLIP header")

    names = fill("", nseq)
    rows = [UInt8[] for _ in 1:nseq]
    read = r.format === :phylip ? read_phylip_interleaved! : read_phylip_sequential!
    read(r, names, rows, alen, line)
    return MSA(rows, names, r.abc)
end

"Split off the name at the start of a line. Spaces inside it become underscores."
function phylip_name(r::MSAReader, line)
    data = r.lines.data
    w = r.namewidth
    length(line) >= w || parsefail(r, "PHYLIP line too short to find sequence name")
    name = data[trimleft(==(0x20), data, trimright(==(0x20), data, line[1:w]))]
    all(c -> isgraphbyte(c) || c == 0x20, name) || parsefail(r, "invalid character(s) in sequence name")
    return String(replace!(name, 0x20 => UInt8('_'))), line[(w + 1):end]
end

"Leave a line for the next alignment to be read."
unread!(r::LineReader, line) = (r.pos = first(line); r.lineno -= 1; nothing)

function read_phylip_interleaved!(r::MSAReader, names, rows, alen, line)
    nseq = length(rows)
    firstblock = true
    while true
        n = length(rows[1])
        idx = 0
        while idx < nseq && !isnothing(line) && !isblank(r.lines.data, line)
            idx += 1
            firstblock && ((names[idx], line) = phylip_name(r, line))
            append_row!(r, rows[idx], line)
            length(rows[idx]) == length(rows[1]) ||
                parsefail(r, "number of residues on line differs from previous seqs in alignment block")
            line = nextline!(r.lines)
        end
        idx == nseq || parsefail(r, "unexpected number of sequences in block (saw ", idx, ", expected ", nseq, ")")
        firstblock = false
        isnothing(line) || !isblank(r.lines.data, line) || (line = nextdata!(r.lines))
        (isnothing(line) || length(rows[1]) >= alen) && break
    end
    length(rows[1]) == alen || parsefail(
        r, "alignment length disagrees with header: header said ", alen, ", parsed ", length(rows[1]),
    )
    isnothing(line) || unread!(r.lines, line)
    return nothing
end

function read_phylip_sequential!(r::MSAReader, names, rows, alen, line)
    nseq = length(rows)
    for (idx, row) in enumerate(rows)
        while !isnothing(line) && length(row) < alen
            isempty(row) && ((names[idx], line) = phylip_name(r, line))
            append_row!(r, row, line)
            line = nextline!(r.lines)
        end
        isnothing(line) || !isblank(r.lines.data, line) || (line = nextdata!(r.lines))
        isnothing(line) && idx < nseq &&
            parsefail(r, "premature end of file: header said to expect ", nseq, " sequences")
        length(row) == alen || parsefail(
            r, "aligned length of sequence disagrees with header: header says ", alen, ", parsed ", length(row),
        )
    end
    isnothing(line) || unread!(r.lines, line)
    return nothing
end

# ---------------------------------------------------------------------------------------
# Writing

"""
    write_msa(output, msa, format)

Write an alignment to a file or `IO` in any of the formats of [`MSAReader`](@ref).
"""
write_msa(path::AbstractString, msa::MSA, format) = open(io -> write_msa(io, msa, format), path, "w")
function write_msa(io::IO, msa::MSA, format)
    fmt = known_format(MSA_FORMATS, format, "alignment file")
    buffer = IOBuffer()
    rows = isnothing(msa.abc) ? msa.rows : [textize(msa.abc, row) for row in msa.rows]
    if fmt in (:stockholm, :pfam)
        write_stockholm(buffer, msa, rows, fmt === :pfam ? max(msa.alen, 1) : 200)
    elseif fmt in (:afa, :a2m)
        write_aligned_fasta(buffer, msa, fmt === :afa ? rows : a2m_rows(msa, rows))
    elseif fmt === :psiblast
        write_psiblast(buffer, msa, rows)
    elseif fmt === :selex
        write_selex(buffer, msa, rows)
    elseif fmt in (:clustal, :clustallike)
        write_clustal(buffer, msa, rows, fmt)
    else
        write_phylip(buffer, msa, rows, fmt === :phylip)
    end
    write(io, take!(buffer))
    return nothing
end

"Write `s` left-justified in `width` bytes."
function pad(io::IO, s, width::Int)
    n = write(io, s)
    for _ in (n + 1):width
        write(io, ' ')
    end
    return nothing
end
"Write a line with a left-justified label and some columns of an alignment row or annotation."
function labelled(io::IO, label, width::Int, row, cols)
    pad(io, label, width)
    write(io, ' ', view(row, cols), '\n')
    return nothing
end

"Column ranges of blocks of `width` columns."
column_blocks(n::Int, width::Int) = (i:min(i + width - 1, n) for i in 1:width:n)
maxwidth(names) = maximum(ncodeunits, names; init = 0)

function write_stockholm(io::IO, msa::MSA, rows, cpl::Int)
    # sequences with the same name are told apart by a numerical prefix
    prefix_width = allunique(msa.names) ? 0 : ndigits(nseq(msa)) + 1
    prefix(i) = prefix_width == 0 ? "" : string(i - 1; pad = prefix_width - 1) * "|"
    nw = maxwidth(msa.names)
    gfw = max(2, maxwidth(first.(msa.gf)))
    gcw = maximum(p -> isnothing(getproperty(msa, last(p))) ? 0 : ncodeunits(first(p)), GC_FIELDS)
    gcw = max(gcw, maxwidth(first.(msa.gc)))
    grw = maximum(p -> isnothing(getproperty(msa, last(p))) ? 0 : 2, GR_FIELDS)
    grw = max(grw, maxwidth(first.(msa.gr)))
    margin = prefix_width + nw + 1
    gcw > 0 && (margin = max(margin, gcw + 6))
    grw > 0 && (margin = max(margin, prefix_width + nw + grw + 7))

    print(io, "# STOCKHOLM 1.0\n")
    prefix_width > 0 &&
        print(io, "# WARNING: seq names have been made unique by adding a prefix of \"<seq#>|\"\n")
    foreach(c -> print(io, '#', c, '\n'), msa.comments)
    isempty(msa.comments) || print(io, '\n')

    gf(tag, value) = (print(io, "#=GF "); pad(io, tag, gfw); print(io, ' ', value, '\n'))
    for (tag, value) in ("ID" => msa.name, "AC" => msa.acc, "DE" => msa.desc, "AU" => msa.author)
        isnothing(value) || gf(tag, value)
    end
    for tag in ("GA", "NC", "TC")
        t1, t2 = msa.cutoffs[GF_CUTOFFS[tag] .+ (0:1)]
        isnothing(t1) || gf(tag, isnothing(t2) ? @sprintf("%.1f", t1) : @sprintf("%.1f %.1f", t1, t2))
    end
    foreach(p -> gf(p...), msa.gf)
    print(io, '\n')

    gs(number, i, tag, value) =
        (print(io, "#=GS ", prefix(number)); pad(io, msa.names[i], nw); print(io, ' ', tag, ' ', value, '\n'))
    if msa.has_weights
        foreach(i -> gs(i, i, "WT", @sprintf("%.2f", msa.weights[i])), 1:nseq(msa))
        print(io, '\n')
    end
    for (tag, values) in ("AC" => msa.sqacc, "DE" => msa.sqdesc)
        isnothing(values) && continue
        foreach(i -> isnothing(values[i]) || gs(i, i, tag, values[i]), 1:nseq(msa))
        print(io, '\n')
    end
    for (k, (tag, values)) in enumerate(msa.gs)
        for i in 1:nseq(msa)
            isnothing(values[i]) && continue
            # like Easel, prefix with the number of the tag instead of the sequence
            foreach(value -> gs(k, i, tag, value), split(values[i], '\n'; keepempty = false))
        end
        print(io, '\n')
    end

    perseq = Pair{String, Vector{OptAnnotation}}[
        tag => values for (tag, values) in ("SS" => msa.ss, "SA" => msa.sa, "PP" => msa.pp) if !isnothing(values)
    ]
    append!(perseq, msa.gr)
    percolumn = Pair{String, Annotation}[
        tag => getproperty(msa, GC_FIELDS[tag]) for tag in ("SS_cons", "SA_cons", "PP_cons", "RF", "MM")
            if !isnothing(getproperty(msa, GC_FIELDS[tag]))
    ]
    append!(percolumn, msa.gc)
    for cols in column_blocks(msa.alen, cpl)
        first(cols) > 1 && print(io, '\n')
        for i in 1:nseq(msa)
            print(io, prefix(i))
            labelled(io, msa.names[i], margin - prefix_width - 1, rows[i], cols)
            for (tag, values) in perseq
                isnothing(values[i]) && continue
                print(io, "#=GR ", prefix(i))
                pad(io, msa.names[i], nw)
                print(io, ' ')
                labelled(io, tag, margin - nw - prefix_width - 7, values[i], cols)
            end
        end
        for (tag, values) in percolumn
            print(io, "#=GC ")
            labelled(io, tag, margin - 6, values, cols)
        end
    end
    print(io, "//\n")
    return nothing
end

"Write lines of 60 residues."
function write_wrapped(io::IO, seq::Vector{UInt8})
    for cols in column_blocks(length(seq), 60)
        write(io, view(seq, cols))
        write(io, '\n')
    end
    return nothing
end

function write_aligned_fasta(io::IO, msa::MSA, rows)
    for i in 1:nseq(msa)
        print(io, '>', msa.names[i])
        isnothing(msa.sqacc) || isnothing(msa.sqacc[i]) || print(io, ' ', msa.sqacc[i])
        isnothing(msa.sqdesc) || isnothing(msa.sqdesc[i]) || print(io, ' ', msa.sqdesc[i])
        print(io, '\n')
        write_wrapped(io, rows[i])
    end
    return nothing
end

"Consensus columns are those marked in the reference annotation, or else residues of the first sequence."
consensus_columns(msa::MSA, rows) = isalnumbyte.(isnothing(msa.rf) ? rows[1] : msa.rf)

function a2m_rows(msa::MSA, rows)
    isempty(rows) && return rows
    consensus = consensus_columns(msa, rows)
    return map(rows) do row
        out = UInt8[]
        for (c, iscons) in zip(row, consensus)
            c == UInt8('O') && (c = UInt8('X'))
            if iscons
                push!(out, isalphabyte(c) ? upperbyte(c) : UInt8('-'))
            elseif isalphabyte(c)
                push!(out, lowerbyte(c))
            end
        end
        out
    end
end

function write_psiblast(io::IO, msa::MSA, rows)
    isempty(rows) && return nothing
    consensus = consensus_columns(msa, rows)
    recase(c, iscons) = !isalnumbyte(c) ? UInt8('-') : iscons ? upperbyte(c) : lowerbyte(c)
    rows = [recase.(row, consensus) for row in rows]
    width = maxwidth(msa.names) + 1
    for cols in column_blocks(msa.alen, 60)
        first(cols) > 1 && print(io, '\n')
        foreach(i -> labelled(io, msa.names[i], width, rows[i], cols), eachindex(rows))
    end
    return nothing
end

function write_selex(io::IO, msa::MSA, rows)
    width = max(4, maxwidth(msa.names))
    percolumn = ("#=CS" => msa.ss_cons, "#=RF" => msa.rf, "#=MM" => msa.mm)
    perseq = ("#=SS" => msa.ss, "#=SA" => msa.sa)
    for cols in column_blocks(msa.alen, 60)
        first(cols) > 1 && print(io, '\n')
        foreach(p -> isnothing(p[2]) || labelled(io, p[1], width, p[2], cols), percolumn)
        for i in eachindex(rows)
            labelled(io, msa.names[i], width, rows[i], cols)
            foreach(p -> isnothing(p[2]) || isnothing(p[2][i]) || labelled(io, p[1], width, p[2][i], cols), perseq)
        end
    end
    return nothing
end

function write_clustal(io::IO, msa::MSA, rows, format::Symbol)
    width = maxwidth(msa.names)
    print(io, format === :clustal ? "CLUSTAL 2.1" : "EASEL (0.49)", " multiple sequence alignment\n")
    consensus = clustal_consensus(msa)
    for cols in column_blocks(msa.alen, 60)
        print(io, '\n')
        foreach(i -> labelled(io, msa.names[i], width, rows[i], cols), eachindex(rows))
        labelled(io, "", width, consensus, cols)
    end
    return nothing
end

const CLUSTAL_STRONG = ("STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW")
const CLUSTAL_WEAK = (
    "CSA", "ATV", "SAG", "STNK", "STPA", "SGND", "SNDEQK", "NDEQHK", "NEQHRK", "FVLIM", "HFY",
)

"Marks for conserved columns. Only digital amino acid alignments have marks for similar residues."
function clustal_consensus(msa::MSA)
    # a bit for each kind of residue seen in a column
    seen = zeros(UInt32, msa.alen)
    bit(c::UInt8) = UInt32(1) << (isalphabyte(c) ? upperbyte(c) - UInt8('A') : 26)
    for row in msa.rows
        seen .|= isnothing(msa.abc) ? bit.(row) : UInt32(1) .<< row
    end
    nkinds = isnothing(msa.abc) ? 26 : msa.abc.K
    group(s) = reduce(|, UInt32(1) .<< digitize(AMINO, s))
    strong, weak = group.(CLUSTAL_STRONG), group.(CLUSTAL_WEAK)
    return map(seen) do v
        v >> nkinds != 0 && return UInt8(' ')
        count_ones(v) == 1 && return UInt8('*')
        (msa.abc === AMINO && v != 0) || return UInt8(' ')
        any(g -> v & ~g == 0, strong) && return UInt8(':')
        any(g -> v & ~g == 0, weak) && return UInt8('.')
        return UInt8(' ')
    end
end

function write_phylip(io::IO, msa::MSA, rows, interleaved::Bool)
    convert_symbol(c) = c in codeunits("._ ") ? UInt8('-') : c == UInt8('~') ? UInt8('?') : upperbyte(c)
    print(io, ' ', nseq(msa), ' ', msa.alen, '\n')
    function write_line(i, cols)
        if first(cols) == 1
            pad(io, view(codeunits(msa.names[i]), 1:min(10, ncodeunits(msa.names[i]))), 10)
            write(io, ' ')
        end
        return write(io, convert_symbol.(view(rows[i], cols)), '\n')
    end
    blocks = column_blocks(msa.alen, 60)
    if interleaved
        for cols in blocks
            first(cols) > 1 && print(io, '\n')
            foreach(i -> write_line(i, cols), eachindex(rows))
        end
    else
        foreach(i -> foreach(cols -> write_line(i, cols), blocks), eachindex(rows))
    end
    return nothing
end
