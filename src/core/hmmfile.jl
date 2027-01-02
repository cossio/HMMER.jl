# Reading and writing profile HMM files (HMMER's ASCII save format).

const HMMER_VERSION = "3.4"
const HMMER_DATE = "Aug 2023"

# --- fast number formatting -----------------------------------------------------------

"""
Write `x` with 5 decimals, right-aligned to `width`, or wider if it does not fit, as C's
`%*.5f`. Returns the position after it.
"""
function write_fixed5(buf::Vector{UInt8}, pos::Int, x::Float32, width::Int)
    # Float32 * 10^5 is exact in double precision, so this rounds exactly as printf does.
    negative = signbit(x)
    n = round(UInt64, abs(Float64(x)) * 1.0e5)
    # -log of denormal numbers can be over 100
    width = max(width, ndigits(n ÷ 100_000) + 6 + negative)
    p = pos + width - 1
    for digit in 1:5
        n, r = divrem(n, UInt64(10))
        buf[p] = UInt8('0') + r % UInt8
        p -= 1
    end
    buf[p] = UInt8('.')
    p -= 1
    while true
        n, r = divrem(n, UInt64(10))
        buf[p] = UInt8('0') + r % UInt8
        p -= 1
        n == 0 && break
    end
    if negative
        buf[p] = UInt8('-')
        p -= 1
    end
    while p >= pos
        buf[p] = UInt8(' ')
        p -= 1
    end
    return pos + width
end

function write_probabilities(io::IO, buf::Vector{UInt8}, p::AbstractVector{Float32})
    pos = 1
    for x in p
        buf[pos] = UInt8(' ')
        if x == 0
            fill!(view(buf, (pos + 1):(pos + 7)), UInt8(' '))
            buf[pos + 8] = UInt8('*')
            pos += 9
        else
            pos = write_fixed5(buf, pos + 1, x == 1 ? 0.0f0 : -log32(x), 8)
        end
    end
    write(io, view(buf, 1:(pos - 1)))
    return nothing
end

"""
    write_hmm(file, hmm; format="3/f", binary=false)
    write_hmm(io, hmm; format="3/f", binary=false)

Write one [`ProfileHMM`](@ref), or an iterable of them, in an ASCII or binary format of HMMER: the
current one, `"3/f"`, an older one, from `"3/a"` to `"3/e"`, or that of HMMER2, `"2"`, which is
only ASCII.
"""
write_hmm(path::AbstractString, hmm; kws...) = open(io -> write_hmm(io, hmm; kws...), path, "w")
write_hmm(io::IO, hmms; kws...) = foreach(hmm -> write_hmm(io, hmm; kws...), hmms)

function write_hmm(io::IO, hmm::ProfileHMM; format::AbstractString = "3/f", binary::Bool = false)
    format == "2" && !binary && return write_hmmer2(io, hmm)
    format in ("3/a", "3/b", "3/c", "3/d", "3/e", "3/f") || fail("No such 3.x output format code ", format, ".")
    version = last(format)
    binary && return write_binary_hmm(io, hmm; version)
    K = hmm.abc.K
    println(io, "HMMER", format, " [", HMMER_VERSION, " | ", HMMER_DATE, version == 'f' ? "]" : "; reverse compatibility mode]")
    write_header(
        io, "NAME" => hmm.name, "ACC" => hmm.acc, "DESC" => hmm.desc, "LENG" => hmm.M,
        "MAXL" => version >= 'c' && hmm.max_length > 0 ? hmm.max_length : nothing,
        "ALPH" => alphabet_name(hmm.abc), "RF" => yesno(hmm.rf), "MM" => version >= 'f' ? yesno(hmm.mm) : nothing,
        "CONS" => version >= 'e' ? yesno(hmm.consensus) : nothing, "CS" => yesno(hmm.cs), "MAP" => yesno(hmm.map), "DATE" => hmm.date,
    )
    commands = isnothing(hmm.comlog) ? () : eachsplit(hmm.comlog, '\n')
    write_header(io, ("COM" => "[$i] $line" for (i, line) in enumerate(commands))...)
    cutoff(x) = maybe(c -> isnucleic(hmm.abc) ? @sprintf("%.2f", c[1]) : @sprintf("%.2f %.2f", c...), x)
    write_header(
        io, "NSEQ" => hmm.nseq > 0 ? hmm.nseq : nothing, "EFFN" => hmm.eff_nseq >= 0 ? six_decimals(hmm.eff_nseq) : nothing,
        "CKSUM" => maybe(Int, hmm.checksum), "GA" => cutoff(hmm.ga), "TC" => cutoff(hmm.tc), "NC" => cutoff(hmm.nc),
    )
    if !isnothing(hmm.evparam)
        ev = hmm.evparam
        location(x) = isfinite(x) ? @sprintf("%8.4f", x) : lpad(general_format(x, 4), 8) # as in C
        if version == 'a'
            @printf(io, "STATS LOCAL     VLAMBDA %f\n", ev[2])
            @printf(io, "STATS LOCAL         VMU %f\n", ev[1])
            @printf(io, "STATS LOCAL        FTAU %f\n", ev[5])
        else
            @printf(io, "STATS LOCAL MSV      %s %8.5f\n", location(ev[1]), ev[2])
            @printf(io, "STATS LOCAL VITERBI  %s %8.5f\n", location(ev[3]), ev[4])
            @printf(io, "STATS LOCAL FORWARD  %s %8.5f\n", location(ev[5]), ev[6])
        end
    end
    print(io, "HMM     ")
    for x in 0:(K - 1)
        print(io, "     ", Char(symbol(hmm.abc, x)), "   ")
    end
    print(io, "\n            m->m     m->i     m->d     i->m     i->i     d->m     d->d\n")

    buf = Vector{UInt8}(undef, 10 * max(K, 7))
    if !isnothing(hmm.composition)
        print(io, "  COMPO ")
        write_probabilities(io, buf, hmm.composition)
        println(io)
    end
    unknown = lowerbyte(symbol(hmm.abc, unknowncode(hmm.abc)))
    annotation(a, k) = isnothing(a) ? UInt8('-') : a[k]
    for k in 0:(hmm.M)
        if k > 0
            print(io, ' ', lpad(k, 6), ' ')
            write_probabilities(io, buf, view(hmm.match, :, k + 1))
            print(io, ' ', lpad(isnothing(hmm.map) ? "-" : string(hmm.map[k]), 6))
            if version >= 'e'
                masked = version >= 'f' && ismasked(hmm, k)
                write(io, ' ', masked ? unknown : annotation(hmm.consensus, k))
            end
            write(io, ' ', annotation(hmm.rf, k))
            version >= 'f' && write(io, ' ', annotation(hmm.mm, k))
            write(io, ' ', annotation(hmm.cs, k), '\n')
        end
        print(io, "        ")
        write_probabilities(io, buf, view(hmm.insert, :, k + 1))
        print(io, "\n        ")
        write_probabilities(io, buf, view(hmm.transitions, :, k + 1))
        println(io)
    end
    println(io, "//")
    return nothing
end

"Write lines of the header of a model, without those that have no value."
write_header(io::IO, lines::Pair...) = foreach(lines) do (tag, value)
    isnothing(value) || println(io, rpad(tag, 6), value)
end
yesno(x) = isnothing(x) ? "no" : "yes"

# --- reading --------------------------------------------------------------------------

"""
    HMMReader(input)

Iterate over the [`ProfileHMM`](@ref)s of a file or `IO`; `"-"` is the standard input. Reads all ASCII
formats of HMMER3 (`HMMER3/a` to `HMMER3/f`), its binary formats (`.h3m`) and the ASCII format of
HMMER2, optionally gzip-compressed (`.gz`).
"""
mutable struct HMMReader <: RecordReader{ProfileHMM}
    bytes::Vector{UInt8}
    path::String
    pos::Int              # start of the next line
    tokpos::Int           # next unread byte of the current line
    lineend::Int          # last byte of the current line
    lineno::Int
    abc::Union{Alphabet, Nothing}
end

function HMMReader(path::AbstractString)
    path == "-" || isfile(path) || fail("HMM file ", path, " not found")
    return HMMReader(read_file(path), path)
end
HMMReader(io::IO) = HMMReader(maybe_gunzip(read(io)), "-")

function HMMReader(bytes::Vector{UInt8}, path::AbstractString)
    r = HMMReader(bytes, String(path), 1, 1, 0, 0, nothing)
    isempty(r.bytes) && fail("HMM file ", path, " is empty")
    return r
end

"""
    read_hmms(input) -> Vector{ProfileHMM}

Read all the profile HMMs of a file or `IO`. See also [`HMMReader`](@ref), which reads one at a time.
"""
read_hmms(path::Input) = collect(HMMReader(path))

"""
    read_hmm(input) -> ProfileHMM

Read a file or `IO` that has exactly one profile HMM.
"""
function read_hmm(path::Input)
    r = HMMReader(path)
    hmm = read_next(r)
    isnothing(hmm) && fail("no HMM found in ", r.path)
    isnothing(read_next(r)) || fail("HMM file ", r.path, " does not contain just one HMM")
    return hmm
end

format_error(r::HMMReader, msg...) = fail("bad format in HMM file ", r.path, ", line ", r.lineno, ": ", msg...)

isblank(c::UInt8) = c == UInt8(' ') || c == UInt8('\t') || c == UInt8('\r')

"Advance to the next line that has data; `false` at end of file."
function next_line!(r::HMMReader)
    bytes = r.bytes
    n = length(bytes)
    while r.pos <= n
        nl = findnext(==(UInt8('\n')), bytes, r.pos)
        r.lineend = isnothing(nl) ? n : nl - 1
        r.tokpos = r.pos
        r.pos = isnothing(nl) ? n + 1 : nl + 1
        r.lineno += 1
        while r.tokpos <= r.lineend && isblank(bytes[r.tokpos])
            r.tokpos += 1
        end
        r.tokpos <= r.lineend && bytes[r.tokpos] != UInt8('#') && return true
    end
    return false
end
require_line!(r::HMMReader) = next_line!(r) || format_error(r, "premature end of file")

"Byte range of the next token on the line, or an empty range."
function next_range!(r::HMMReader)
    bytes = r.bytes
    p = r.tokpos
    @inbounds while p <= r.lineend && isblank(bytes[p])
        p += 1
    end
    first = p
    @inbounds while p <= r.lineend && !isblank(bytes[p])
        p += 1
    end
    r.tokpos = p
    return first:(p - 1)
end
next_token!(r::HMMReader) = String(r.bytes[next_range!(r)])
function require_token!(r::HMMReader, what)
    tok = next_token!(r)
    isempty(tok) && format_error(r, "missing ", what)
    return tok
end
function rest_of_line!(r::HMMReader)
    line = lstrip(String(r.bytes[(r.tokpos):(r.lineend)]))
    return String(chopsuffix(line, "\r"))
end

function require_number!(::Type{T}, r::HMMReader, what) where {T}
    tok = require_token!(r, what)
    x = tryparse(T, tok)
    isnothing(x) && format_error(r, "invalid ", what, ": ", tok)
    return x
end

"Read one probability, saved as a negative natural log, or `*` for zero."
function read_probability!(r::HMMReader)
    range = next_range!(r)
    isempty(range) && format_error(r, "too few probability fields")
    bytes = r.bytes
    @inbounds bytes[first(range)] == UInt8('*') && return 0.0f0
    mantissa = 0
    decimals = -1
    simple = length(range) <= 15
    @inbounds for p in range
        c = bytes[p]
        if UInt8('0') <= c <= UInt8('9')
            mantissa = 10mantissa + (c - UInt8('0'))
            decimals >= 0 && (decimals += 1)
        elseif c == UInt8('.') && decimals < 0
            decimals = 0
        else
            simple = false
            break
        end
    end
    if simple # both operands are exact, so the quotient is correctly rounded
        x = mantissa / exp10_table[max(decimals, 0) + 1]
    else
        tok = String(bytes[range])
        parsed = tryparse(Float64, tok)
        isnothing(parsed) && format_error(r, "invalid probability field: ", tok)
        x = parsed
    end
    return exp32(Float32(-1.0 * x))
end
const exp10_table = Tuple(10.0^i for i in 0:15)

function read_probabilities!(r::HMMReader, p::AbstractVector{Float32})
    for i in eachindex(p)
        p[i] = read_probability!(r)
    end
    return p
end

has_next(r::HMMReader) = !isnothing(binary_hmm_version(r.bytes, r.pos)) ||
    next_line!(HMMReader(r.bytes, r.path, r.pos, r.tokpos, r.lineend, r.lineno, r.abc))

function read_next(r::HMMReader)
    isnothing(binary_hmm_version(r.bytes, r.pos)) || return next_binary_hmm!(r)
    next_line!(r) || return nothing
    tag = next_token!(r)
    m = match(r"^HMMER3/([a-f])$", tag)
    tag == "HMMER2.0" && return read_hmmer2!(r)
    isnothing(m) && format_error(r, "format tag is '", tag, "', expected HMMER2.0 or one of HMMER3/a to HMMER3/f")
    version = only(m[1])
    hmm, _ = read_header!(r, version)
    (; M, abc) = hmm
    hmm.match[1, 1] = 1 # node 0 is not used, but is still a distribution

    require_line!(r) # column headings of the transitions
    require_line!(r)
    start = r.tokpos
    if next_token!(r) == "COMPO"
        hmm.composition = read_probabilities!(r, Vector{Float32}(undef, abc.K))
        require_line!(r)
    else
        r.tokpos = start
    end
    for k in 0:M
        if k > 0
            require_line!(r)
            tok = require_token!(r, "node number")
            tok == string(k) || format_error(r, "expected match line to start with $k (of $M); saw ", tok)
            read_probabilities!(r, view(hmm.match, :, k + 1))
            maptok = require_token!(r, "MAP field")
            if !isnothing(hmm.map)
                col = tryparse(Int, maptok)
                isnothing(col) && format_error(r, "invalid MAP field: ", maptok)
                hmm.map[k] = col
            end
            version >= 'e' && read_annotation!(r, hmm.consensus, k, "CONS")
            read_annotation!(r, hmm.rf, k, "RF")
            version >= 'f' && read_annotation!(r, hmm.mm, k, "MM")
            read_annotation!(r, hmm.cs, k, "CS")
        end
        k == 0 || require_line!(r)
        read_probabilities!(r, view(hmm.insert, :, k + 1))
        require_line!(r)
        read_probabilities!(r, view(hmm.transitions, :, k + 1))
    end
    require_line!(r)
    next_token!(r) == "//" || format_error(r, "missing trailing //")
    version < 'e' && set_consensus!(hmm)
    return hmm
end

"""
Read the lines before the parameters of a model, in the given version of the format: from `a` to `f`,
or `2` for HMMER2. Returns the model with what they say, and the background of HMMER2 models.
"""
function read_header!(r::HMMReader, version::Char)
    hmmer2 = version == '2'
    fields = Dict{Symbol, Any}()
    abc, M = nothing, 0
    ev = fill(NaN32, 6)
    null = Float32[]
    annotated = Symbol[]
    score_threshold() = require_number!(Float64, r, "score threshold")
    while true
        require_line!(r)
        tag = next_token!(r)
        if tag == "NAME"
            fields[:name] = require_token!(r, "name")
        elseif tag == "ACC"
            fields[:acc] = require_token!(r, "accession")
        elseif tag == "DESC"
            desc = rest_of_line!(r)
            fields[:desc] = hmmer2 ? desc : String(rstrip(desc))
        elseif tag == "LENG"
            M = require_number!(Int, r, "model length")
            M > 0 || format_error(r, "invalid model length ", M)
        elseif tag == "MAXL" && version >= 'c'
            fields[:max_length] = require_number!(Int, r, "maximum length")
        elseif tag == "ALPH"
            name = require_token!(r, "alphabet")
            abc = hmmer2 ? get(HMMER2_ALPHABETS, lowercase(name), nothing) : alphabet_from_name(name)
            isnothing(abc) && format_error(r, "unsupported alphabet ", name)
            check_alphabet!(r, abc)
        elseif haskey(ANNOTATION_TAGS, tag)
            field, since = ANNOTATION_TAGS[tag]
            read_flag!(r, tag) && version >= since && push!(annotated, field)
        elseif tag == "DATE"
            fields[:date] = rest_of_line!(r)
        elseif tag == "COM"
            hmmer2 || require_token!(r, "command number")
            line = rest_of_line!(r)
            fields[:comlog] = haskey(fields, :comlog) ? string(fields[:comlog], '\n', line) : line
        elseif tag == "NSEQ"
            fields[:nseq] = require_number!(Int, r, "number of sequences")
        elseif tag == "EFFN" && !hmmer2
            fields[:eff_nseq] = require_number!(Float64, r, "effective number of sequences")
            fields[:eff_nseq] > 0 || format_error(r, "invalid effective number of sequences")
        elseif tag == "CKSUM" && !hmmer2
            fields[:checksum] = require_number!(Int, r, "checksum") % UInt32
        elseif tag == "STATS" && !hmmer2
            read_stats!(ev, r, version)
        elseif tag in ("GA", "TC", "NC")
            isnothing(abc) && !hmmer2 && format_error(r, tag, " line precedes ALPH line")
            c = score_threshold()
            fields[Symbol(lowercase(tag))] = (c, !hmmer2 && isnucleic(abc) ? c : score_threshold())
        elseif tag == "NULE" && hmmer2
            isnothing(abc) && format_error(r, "ALPH must precede NULE in HMMER2 save files")
            null = [read_hmmer2_score!(r, Float32(1 / abc.K)) for _ in 1:(abc.K)]
        elseif tag == "HMM"
            break
        end # unknown tags are ignored, as in HMMER
    end
    isempty(get(fields, :name, "")) && format_error(r, "no NAME found for HMM")
    M > 0 || format_error(r, "no LENG found for HMM")
    isnothing(abc) && format_error(r, "no ALPH found for HMM")
    hmmer2 && isempty(null) && format_error(r, "no NULE found for HMM")
    if !all(isnan, ev)
        any(isnan, ev) && format_error(r, "missing one or more STATS parameter lines")
        fields[:evparam] = Tuple(ev)
    end
    for field in annotated
        fields[field] = field === :map ? zeros(Int, M) : fill(UInt8('-'), M)
    end
    return ProfileHMM(M, abc; fields...), null
end

# The field for each annotation of match states, and the first version of the format that has it
const ANNOTATION_TAGS = Dict("RF" => (:rf, '2'), "MM" => (:mm, 'f'), "CONS" => (:consensus, 'e'), "CS" => (:cs, '2'), "MAP" => (:map, '2'))

"All models of a file must have the same alphabet."
function check_alphabet!(r::HMMReader, abc::Alphabet)
    isnothing(r.abc) && (r.abc = abc)
    r.abc === abc || format_error(r, "the file contains different alphabets")
    return nothing
end

function read_flag!(r::HMMReader, tag)
    value = lowercase(require_token!(r, "yes/no"))
    value in ("yes", "no") || format_error(r, tag, " line must say yes or no")
    return value == "yes"
end

function next_binary_hmm!(r::HMMReader)
    c = ByteCursor(r.bytes, r.pos, r.path)
    hmm = read_binary_hmm!(c)
    isnothing(r.abc) && (r.abc = hmm.abc)
    hmm.abc === r.abc || fail("HMM file ", r.path, " contains different alphabets")
    r.pos = c.pos
    return hmm
end

function read_annotation!(r::HMMReader, annotation, k, what)
    range = next_range!(r)
    isempty(range) && format_error(r, "missing ", what, " field on match line for node ", k)
    isnothing(annotation) || (annotation[k] = r.bytes[first(range)])
    return nothing
end

function read_stats!(ev::Vector{Float32}, r::HMMReader, version::Char)
    uppercase(require_token!(r, "STATS mode")) == "LOCAL" || format_error(r, "expected STATS LOCAL")
    what = uppercase(require_token!(r, "STATS field"))
    x = require_number!(Float64, r, "STATS value")
    if version >= 'b'
        y = require_number!(Float64, r, "STATS value")
        i = findfirst(==(what), ("MSV", "VITERBI", "FORWARD"))
        isnothing(i) && format_error(r, "unrecognized STATS field ", what)
        ev[2i - 1], ev[2i] = x, y
    elseif what == "VLAMBDA"
        ev[2] = ev[4] = ev[6] = x
    elseif what == "VMU"
        ev[1] = ev[3] = x
    elseif what == "FTAU"
        ev[5] = x
    else
        format_error(r, "unrecognized STATS field ", what)
    end
    return ev
end

"""
    fetch_hmm(input, key) -> ProfileHMM

Retrieve the profile HMM named `key`, or with accession `key`, from an HMM file or `IO`. This is fast
if the file has an index, from [`hmmfetch`](@ref) or [`hmmpress`](@ref), that is not older than it.
"""
function fetch_hmm(path::Input, key::AbstractString)
    indexed = open_index(path)
    isnothing(indexed) || return fetch_indexed(indexed..., key)
    for hmm in HMMReader(path)
        has_key(hmm, key) && return hmm
    end
    return fail("HMM ", key, " not found in file ", input_name(path))
end
has_key(hmm::ProfileHMM, key) = hmm.name == key || hmm.acc == key

"""
    fetch_hmms(input, keys) -> Vector{ProfileHMM}

The profile HMMs of a file or `IO` that have a name or accession in `keys`. They are in the order of the
keys, which must all be there, if the file has an index; and otherwise in that of the file.
"""
function fetch_hmms(path::Input, keys)
    indexed = open_index(path)
    isnothing(indexed) || return [fetch_indexed(indexed..., key) for key in keys]
    keys = Set(keys)
    return [hmm for hmm in HMMReader(path) if hmm.name in keys || hmm.acc in keys]
end

"An index of an HMM file and a reader of the file that it is for; or `nothing`."
function open_index(path::Input)
    path isa AbstractString && isfile(path) || return nothing
    for (index, file) in ((path * ".h3i", path * ".h3m"), (path * ".ssi", path))
        isfile(index) && isfile(file) && mtime(index) >= mtime(path) || continue
        return SSIIndex(index), HMMReader(Mmap.mmap(file), file)
    end
    return nothing
end

function fetch_indexed(index::SSIIndex, r::HMMReader, key)
    record = find_record(index, key)
    isnothing(record) && fail("HMM ", key, " not found in SSI index for file ", r.path)
    0 <= record.offset < length(r.bytes) || fail("SSI index ", index.path, " is not for this version of ", r.path)
    hmm = read_next(HMMReader(r.bytes, r.path, record.offset + 1, record.offset + 1, 0, 0, nothing))
    !isnothing(hmm) && has_key(hmm, key) || fail("SSI index ", index.path, " is not for this version of ", r.path)
    return hmm
end

"""
    index_hmms(path) -> (; models, accessions)

Write the index of an HMM file, which makes [`fetch_hmm`](@ref) fast, next to it: a file with the
extension `.ssi`. Returns how many names of models and accessions it has.
"""
function index_hmms(path::AbstractString)
    path == "-" && fail("Can't use - with --index, can't index <stdin>.")
    isfile(path) && isgzipped(path) && fail("can't index HMM file ", path, ", which is compressed")
    isfile(path * ".ssi") && fail("SSI index ", path, ".ssi already exists; delete or rename it")
    r = HMMReader(path)
    records, aliases = IndexedRecord[], Pair{String, String}[]
    while true
        # where the next model starts
        offset = something(findnext(!isspace ∘ Char, r.bytes, r.pos), r.pos) - 1
        hmm = read_next(r)
        isnothing(hmm) && break
        push!(records, IndexedRecord(hmm.name, 1, offset))
        isnothing(hmm.acc) || push!(aliases, hmm.acc => hmm.name)
    end
    index = sprint(io -> write_ssi(io, [String(path)], records, aliases))
    write(path * ".ssi", index)
    return (; models = length(records), accessions = length(aliases))
end
