# The reports of the search programs.

const TEXT_WIDTH = 120
const RULE = "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -"

function write_banner(io::IO, program, purpose)
    return print(
        io, "# ", program, " :: ", purpose, "\n# HMMER ", HMMER_VERSION, " (", HMMER_DATE, "); http://hmmer.org/\n",
        "# Copyright (C) 2023 Howard Hughes Medical Institute.\n",
        "# Freely distributed under the BSD open source license.\n", RULE, '\n'
    )
end

# As in C, widths count bytes
padright(s::AbstractString, w)::String = ncodeunits(s) >= w ? s : string(s, " "^(w - ncodeunits(s)))
padleft(s::AbstractString, w)::String = ncodeunits(s) >= w ? s : string(" "^(w - ncodeunits(s)), s)
padleft(n::Integer, w) = padleft(string(n), w)
"At most `n` bytes of `s`, as `%.*s` prints. Nothing if `s` is absent."
truncated(::Nothing, n) = ""
truncated(s::String, ::Nothing) = s
truncated(s::String, n::Int) = ncodeunits(s) <= n ? s : String(codeunits(s)[1:n])

# made once, as this takes longer than using them
const EXPONENT_FORMATS = [Printf.Format("%.$(n)e") for n in 0:5]
const FIXED_FORMATS = [Printf.Format("%.$(n)f") for n in 0:9]

"""
Format `x` with `digits` significant digits (at most 6), as C's `%g` does. (Julia's `%g` chooses the
notation before rounding: it prints 9.99e-5 as `1e-04` rather than `0.0001`.)
"""
function general_format(x::Real, digits::Int)
    digits == 2 && 1.0e-290 < x < 1.0e290 && return short_format(Float64(x))
    return exact_format(x, digits)
end
function exact_format(x::Real, digits::Int)
    isfinite(x) || return isnan(x) ? "nan" : x > 0 ? "inf" : "-inf"
    s = Printf.format(EXPONENT_FORMATS[digits], x)
    mantissa, exponent = split(s, 'e')
    e = parse(Int, exponent)
    trim(s) = '.' in s ? rstrip(rstrip(s, '0'), '.') : s
    -4 <= e < digits || return string(trim(mantissa), 'e', exponent)
    return String(trim(Printf.format(FIXED_FORMATS[digits - e], x)))
end
evalue_string(x) = padleft(general_format(x, 2), 9)

# Reports have many numbers, and `Printf` is slow: it would take longer to write some results
# than to find them. These two functions give the same as C's `%.2g` and `%.*f`.

"`general_format(x, 2)`, for an `x` that is neither huge nor tiny."
function short_format(x::Float64)
    e = floor(Int, log10(x))
    m = x / exp10(Float64(e - 1))
    if m < 10
        e -= 1
        m = x / exp10(Float64(e - 1))
    end
    r = round(Int, m)
    abs(abs(m - r) - 0.5) < 1.0e-9 && return exact_format(x, 2) # a tie, or too close to one
    r == 100 && ((r, e) = (10, e + 1))
    a, b = divrem(r, 10)
    e == 1 && return string(r)
    e == 0 && return b == 0 ? string(a) : string(a, '.', b)
    -4 <= e < 0 && return string("0.", "0"^(-e - 1), b == 0 ? a : r)
    return string(a, b == 0 ? "" : ".$b", e < 0 ? "e-" : "e+", abs(e) < 10 ? "0" : "", abs(e))
end

"`x` with `decimals` decimals, from one to three, in at least `width` columns."
function fixed(x::AbstractFloat, decimals::Int, width::Int)
    unit = 10^decimals
    y = abs(Float64(x)) * unit
    # leave infinities, and what is a tie or too close to one
    y < 1.0e8 && abs(abs(y - round(y)) - 0.5) > 1.0e-6 || return padleft(Printf.format(FIXED_FORMATS[decimals + 1], x), width)
    rest = round(Int, y)
    negative = signbit(x)
    len = max(width, negative + 1 + decimals + ndigits(rest ÷ unit))
    text = fill(UInt8(' '), len)
    at = len
    for _ in 1:decimals
        rest, digit = divrem(rest, 10)
        text[at] = UInt8('0') + digit % UInt8
        at -= 1
    end
    text[at] = UInt8('.')
    while true
        at -= 1
        rest, digit = divrem(rest, 10)
        text[at] = UInt8('0') + digit % UInt8
        rest == 0 && break
    end
    negative && (text[at - 1] = UInt8('-'))
    return String(text)
end
fixed1(x::AbstractFloat, width::Int) = fixed(x, 1, width)
or_dash(s) = something(nonempty(s), "-")

"Write fields separated by spaces. `row` is an empty buffer, to write them all at once."
function write_row(io::IO, row::IOBuffer, fields::Tuple)
    join(row, fields, ' ')
    println(row)
    return write(io, take!(row))
end

"What reports call a hit, a model or a sequence: its accession if `acc`, when it has one."
shown_name(x, acc::Bool)::String = something(acc ? nonempty(x.acc) : nothing, x.name)

"""
    write_results(io, result; acc=false, noali=false, textw=120)

Write a search result in the format of the HMMER programs. Options:
- `acc`: show accessions instead of names, where available
- `noali`: leave out the alignments
- `textw`: maximum width of lines, at least 120; `nothing` for no limit
"""
function write_results(io::IO, r::SearchResult; acc::Bool = false, noali::Bool = false, textw::Union{Integer, Nothing} = TEXT_WIDTH)
    write_query(io, r.query)
    write_hits(io, r; acc, noali, textw)
    return println(io, "//")
end

"All of the report but the description of the query."
function write_hits(io::IO, r::SearchResult; acc::Bool = false, noali::Bool = false, textw::Union{Integer, Nothing} = TEXT_WIDTH)
    write_targets(io, r, acc, textw)
    print(io, "\n\n")
    write_domains(io, r, acc, noali, textw)
    print(io, "\n\n")
    return write_statistics(io, r)
end

"Mark targets that are included for the first time, or no longer, in an iterative search."
function novelty(r::SearchResult, h::Hit)
    isnothing(r.previous) && return ' '
    return h.included == (h.name in r.previous) ? ' ' : h.included ? '+' : '-'
end

write_query(io::IO, hmm::ProfileHMM) = write_query(io, hmm, "M")
write_query(io::IO, sq::Sequence) = write_query(io, sq, "L")
function write_query(io::IO, query, symbol)
    println(io, "Query:       ", query.name, "  [", symbol, "=", length(query), "]")
    isempty(something(query.acc, "")) || println(io, "Accession:   ", query.acc)
    return isempty(something(query.desc, "")) || println(io, "Description: ", query.desc)
end

"Space for the description, if other fields take `used` columns."
description_width(textw, used) = maybe(w -> max(32, w - used), textw)

function write_targets(io::IO, r::SearchResult, acc::Bool, textw)
    w = max(8, acc ? r.shown_width : r.name_width)
    descw = description_width(textw, w + 61)
    print(
        io, "Scores for complete sequence", r.scan ? "" : "s", " (score includes all domains):\n",
        "   --- full sequence ---   --- best 1 domain ---    -#dom-\n",
        "    E-value  score  bias    E-value  score  bias    exp  N  ", padright(r.scan ? "Model" : "Sequence", w), " Description\n",
        "    ------- ------ -----    ------- ------ -----   ---- --  ", padright("--------", w), " -----------\n"
    )
    significant = true
    row = IOBuffer()
    for h in r
        if significant && !h.included
            print(io, "  ------ inclusion threshold ------\n")
            significant = false
        end
        d = h.domains[h.best_domain]
        write_row(
            io, row, (
                novelty(r, h), evalue_string(h.evalue), fixed1(h.score, 6), fixed1(h.bias, 5), "", evalue_string(d.i_evalue), fixed1(d.score, 6), fixed1(d.bias, 5), "",
                fixed1(h.expected_domains, 5), padleft(count(d -> d.reported, h.domains), 2), "", padright(shown_name(h, acc), w), "", truncated(h.desc, descw),
            )
        )
    end
    return isempty(r) && print(io, "\n   [No hits detected that satisfy reporting thresholds]\n")
end

edge(at_edge, c) = at_edge ? c : '.'

function write_domains(io::IO, r::SearchResult, acc::Bool, noali::Bool, textw)
    print(io, "Domain annotation for each ", r.scan ? "model" : "sequence", noali ? "" : " (and alignments)", ":\n")
    buffer = IOBuffer()
    for h in r
        write_domains(buffer, r, h, acc, noali, textw)
        write(io, take!(buffer))
    end
    return isempty(r) && print(io, "\n   [No targets detected that satisfy reporting thresholds]\n")
end

function write_domains(io::IO, r::SearchResult, h::Hit, acc::Bool, noali::Bool, textw)
    name = shown_name(h, acc)
    print(io, ">> ", name, "  ", truncated(h.desc, description_width(textw, ncodeunits(name) + 5)), '\n')
    reported = filter(d -> d.reported, h.domains)
    if isempty(reported)
        print(io, "   [No individual domains that satisfy reporting thresholds (although complete target did)]\n\n")
        return nothing
    end
    print(
        io,
        "   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc\n",
        " ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----\n"
    )
    edges(from, to, length) = string(edge(from == 1, '['), edge(to == length, ']'))
    for (n, d) in enumerate(reported)
        a = d.alignment
        join(
            io, (
                "", padleft(n, 3), d.included ? "!" : "?", fixed1(d.score, 6), fixed1(d.bias, 5), evalue_string(d.c_evalue), evalue_string(d.i_evalue),
                padleft(a.hmm_from, 7), padleft(a.hmm_to, 7), edges(a.hmm_from, a.hmm_to, a.model_length),
                padleft(a.seq_from, 7), padleft(a.seq_to, 7), edges(a.seq_from, a.seq_to, a.seq_length),
                padleft(d.env_from, 7), padleft(d.env_to, 7), edges(d.env_from, d.env_to, a.seq_length), fixed(d.accuracy, 2, 4),
            ), ' '
        )
        println(io)
    end
    println(io)
    noali && return nothing
    print(io, "  Alignments for each domain:\n")
    for (n, d) in enumerate(reported)
        print(io, "  == domain ", n, "  score: ", fixed1(d.score, 0), " bits;  conditional E-value: ", general_format(d.c_evalue, 2), '\n')
        hmm_name, seq_name = acc ? alignment_accessions(r, h, d.alignment) : (d.alignment.hmm_name, d.alignment.seq_name)
        write_alignment(io, d.alignment, textw; hmm_name, seq_name)
        println(io)
    end
    return nothing
end

"""
Names of the model and the sequence of an alignment, if accessions are preferred. The model
may not be the query, if that is a sequence too.
"""
function alignment_accessions(r, h::Hit, a::Alignment)
    query = shown_name(r.query, true)
    r.scan && return shown_name(h, true), query
    return r.query isa ProfileHMM ? query : a.hmm_name, shown_name(h, true)
end

function write_alignment(io::IO, a::Alignment, width::Union{Integer, Nothing}; hmm_name = a.hmm_name, seq_name = a.seq_name)
    namew = max(ncodeunits(hmm_name), ncodeunits(seq_name))
    step = a.seq_from < a.seq_to ? 1 : -1 # on the reverse strand, coordinates decrease
    coordw = maximum(ndigits, (a.hmm_from, a.hmm_to, a.seq_from, a.seq_to))
    n = length(a)
    block = isnothing(width) ? n : width - namew - 2coordw - 5
    block < n && (block = max(block, 40))
    margin = " "^(namew + coordw + 3)
    i, k = a.seq_from, a.hmm_from
    for from in 1:block:n
        cols = from:min(from + block - 1, n)
        part(line) = SubString(line, first(cols), last(cols))
        from > 1 && println(io)
        nk = count(!=(UInt8('.')), view(codeunits(a.model), cols))
        ni = count(!=(UInt8('-')), view(codeunits(a.sequence), cols))
        isnothing(a.cs) || println(io, margin, ' ', part(a.cs), " CS")
        isnothing(a.rf) || println(io, margin, ' ', part(a.rf), " RF")
        println(io, "  ", padleft(hmm_name, namew), ' ', lpad(k, coordw), ' ', part(a.model), ' ', rpad(k + nk - 1, coordw))
        println(io, margin, ' ', part(a.match))
        start, stop = ni > 0 ? (lpad(i, coordw), rpad(i + step * (ni - 1), coordw)) : (lpad('-', coordw), lpad('-', coordw))
        println(io, "  ", padleft(seq_name, namew), ' ', start, ' ', part(a.sequence), ' ', stop)
        println(io, margin, ' ', part(a.posterior), " PP")
        k += nk
        i += step * ni
    end
    return
end
Base.show(io::IO, ::MIME"text/plain", a::Alignment) = write_alignment(io, a, max(displaysize(io)[2], 40))
Base.show(io::IO, a::Alignment) = print(io, "Alignment(", repr(a.hmm_name), ", ", repr(a.seq_name), ", ", length(a), " columns)")

function time_string(seconds)
    hundredths = floor(Int, seconds * 100)
    s, cs = divrem(hundredths, 100)
    return @sprintf("%02d:%02d:%02d.%02d", s ÷ 3600, s ÷ 60 % 60, s % 60, cs)
end

write_times(io::IO, cpu, elapsed = cpu) =
    @printf(io, "# CPU time: %.2fu 0.00s %s Elapsed: %s\n", cpu, time_string(cpu), time_string(elapsed))

"The first lines of the statistics of a search: what was compared."
function write_search_size(io::IO, r)
    c = r.counts
    print(io, "Internal pipeline statistics summary:\n-------------------------------------\n")
    return if r.scan
        @printf(io, "Query sequence(s):           %15d  (%d residues searched)\n", c.sequences, c.residues)
        @printf(io, "Target model(s):             %15d  (%d nodes)\n", c.models, c.nodes)
    else
        @printf(io, "Query model(s):              %15d  (%d nodes)\n", c.models, c.nodes)
        @printf(io, "Target sequences:            %15d  (%d residues searched)\n", c.sequences, c.residues)
    end
end

"The last lines of the statistics of a search."
function write_search_speed(io::IO, r)
    write_times(io, r.cpu_seconds, r.elapsed_seconds)
    return @printf(io, "# Mc/sec: %.2f\n", r.counts.residues * Float64(r.counts.nodes) / (r.elapsed_seconds * 1.0e6))
end

function write_statistics(io::IO, r::SearchResult)
    write_search_size(io, r)
    c, o = r.counts, r.options
    ntargets = r.scan ? c.models : c.sequences
    for (name, n, p) in (("MSV", c.msv, o.F1), ("bias", c.bias, o.F1), ("Vit", c.viterbi, o.F2), ("Fwd", c.forward, o.F3))
        @printf(
            io, "Passed %s filter:%s%15d  (%s); expected %.1f (%s)\n",
            name, " "^(14 - length(name)), n, general_format(n / ntargets, 6), p * ntargets, general_format(p, 6)
        )
    end
    @printf(io, "Initial search space (Z):    %15.0f  %s\n", r.Z, isnothing(o.Z) ? "[actual number of targets]" : "[as set by --Z on cmdline]")
    @printf(io, "Domain search space  (domZ): %15.0f  %s\n", r.domZ, isnothing(o.domZ) ? "[number of targets reported over threshold]" : "[as set by --domZ on cmdline]")
    return write_search_speed(io, r)
end

"Widths of the names and accessions of the targets and of the query in tables."
table_widths(r) = (
    max(20, r.name_width), max(10, r.acc_width), max(20, ncodeunits(r.query.name)), max(10, ncodeunits(something(r.query.acc, ""))),
)

"""
    write_target_table(io, result; header=true)

Write the hits of a search as a table, in the format of the option `--tblout` of HMMER programs.
"""
function write_target_table(io::IO, r::SearchResult; header::Bool = true)
    tw, taw, qw, qaw = table_widths(r)
    if header
        print(io, '#', " "^(tw + qw + taw + qaw + 2), " --- full sequence ---- --- best 1 domain ---- --- domain number estimation ----\n")
        print(
            io, '#', padright(" target name", tw - 1), ' ', padright("accession", taw), ' ', padright("query name", qw), ' ', padright("accession", qaw),
            "   E-value  score  bias   E-value  score  bias   exp reg clu  ov env dom rep inc description of target\n"
        )
        print(
            io, '#', padleft("-"^19, tw - 1), ' ', padleft("-"^10, taw), ' ', padleft("-"^20, qw), ' ', padleft("-"^10, qaw),
            " --------- ------ ----- --------- ------ -----   --- --- --- --- --- --- --- --- ---------------------\n"
        )
    end
    query = string(padright(r.query.name, qw), ' ', padright(or_dash(r.query.acc), qaw))
    row = IOBuffer()
    for h in r
        d = h.domains[h.best_domain]
        write_row(
            io, row, (
                padright(h.name, tw), padright(or_dash(h.acc), taw), query, evalue_string(h.evalue), fixed1(h.score, 6), fixed1(h.bias, 5),
                evalue_string(d.i_evalue), fixed1(d.score, 6), fixed1(d.bias, 5), fixed1(h.expected_domains, 5),
                padleft(h.nregions, 3), padleft(h.nclustered, 3), padleft(h.noverlaps, 3), padleft(h.nenvelopes, 3), padleft(length(h.domains), 3),
                padleft(count(d -> d.reported, h.domains), 3), padleft(count(d -> d.included, h.domains), 3), or_dash(h.desc),
            )
        )
    end
    return
end

"""
    write_domain_table(io, result; header=true)

Write the domains found in a search as a table, in the format of the option `--domtblout` of
HMMER programs.
"""
function write_domain_table(io::IO, r::SearchResult; header::Bool = true)
    tw, taw, qw, qaw = table_widths(r)
    if header
        print(io, '#', " "^(tw + qw + taw + qaw + 14), "  --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord\n")
        print(
            io, '#', padright(" target name", tw - 1), ' ', padright("accession", taw), "  tlen ", padright("query name", qw), ' ', padright("accession", qaw),
            "  qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target\n"
        )
        print(
            io, '#', padleft("-"^19, tw - 1), ' ', padleft("-"^10, taw), " ----- ", padleft("-"^20, qw), ' ', padleft("-"^10, qaw),
            " ----- --------- ------ ----- --- --- --------- --------- ------ ----- ----- ----- ----- ----- ----- ----- ---- ---------------------\n"
        )
    end
    query = string(padright(r.query.name, qw), ' ', padright(or_dash(r.query.acc), qaw))
    row = IOBuffer()
    for h in r
        reported = filter(d -> d.reported, h.domains)
        for (n, d) in enumerate(reported)
            a = d.alignment
            tlen, qlen = r.scan ? (a.model_length, a.seq_length) : (a.seq_length, a.model_length)
            write_row(
                io, row, (
                    padright(h.name, tw), padright(or_dash(h.acc), taw), padleft(tlen, 5), query, padleft(qlen, 5),
                    evalue_string(h.evalue), fixed1(h.score, 6), fixed1(h.bias, 5), padleft(n, 3), padleft(length(reported), 3),
                    evalue_string(d.c_evalue), evalue_string(d.i_evalue), fixed1(d.score, 6), fixed1(d.bias, 5),
                    padleft(a.hmm_from, 5), padleft(a.hmm_to, 5), padleft(a.seq_from, 5), padleft(a.seq_to, 5),
                    padleft(d.env_from, 5), padleft(d.env_to, 5), fixed(d.accuracy, 2, 4), or_dash(h.desc),
                )
            )
        end
    end
    return
end

"""
    write_pfam_table(io, result)

Write the hits of a search, and then their domains, in the format of the option `--pfamtblout`
of HMMER programs.
"""
function write_pfam_table(io::IO, r::SearchResult)
    w = max(20, r.name_width)
    print(io, "# Sequence scores\n# ---------------\n#\n")
    print(io, "# ", padright("name", w - 1), "   bits   E-value   n   exp  bias    description\n")
    print(io, "# ", padleft("-"^19, w - 1), " ------ --------- --- ----- -----    ---------------------\n")
    row = IOBuffer()
    for h in r
        write_row(
            io, row, (
                padright(h.name, w), "", fixed1(h.score, 6), evalue_string(h.evalue), padleft(length(h.domains), 3),
                fixed1(h.expected_domains, 5), fixed1(h.bias, 5), "", "", "", or_dash(h.desc),
            )
        )
    end
    domains = [(h, n, d) for h in r for (n, d) in enumerate(Iterators.filter(d -> d.reported, h.domains))]
    function before((h1, _, a), (h2, _, b))
        x, y = sort_key(a, r.options), sort_key(b, r.options)
        x == y || return x > y
        return h1.name == h2.name ? a.alignment.seq_from < b.alignment.seq_from : h1.name < h2.name
    end
    sort!(domains; lt = before)
    print(io, "\n# Domain scores\n# -------------\n#\n")
    print(io, "# ", padright(" name", w - 1), "   bits   E-value   hit  bias env-st env-en ali-st ali-en hmm-st hmm-en     description\n")
    print(io, "# ", padleft("-"^19, w - 1), " ------ --------- ----- ----- ------ ------ ------ ------ ------ ------      ---------------------\n")
    for (h, n, d) in domains
        a = d.alignment
        write_row(
            io, row, (
                padright(h.name, w), "", fixed1(d.score, 6), evalue_string(d.i_evalue), padleft(n, 5), fixed1(d.bias, 5),
                padleft(d.env_from, 6), padleft(d.env_to, 6), padleft(a.seq_from, 6), padleft(a.seq_to, 6),
                padleft(a.hmm_from, 6), padleft(a.hmm_to, 6), "", "", "", "", or_dash(h.desc),
            )
        )
    end
    return
end

"The comments at the end of a table. `mode` is `SEARCH` or `SCAN`."
function write_table_tail(io::IO, program, mode, query, target, command)
    return print(
        io, "#\n# Program:         ", program, "\n# Version:         ", HMMER_VERSION, " (", HMMER_DATE, ")\n",
        "# Pipeline mode:   ", mode, "\n# Query file:      ", query, "\n# Target file:     ", target,
        "\n# Option settings: ", command, "\n# Current dir:     ", pwd(), "\n# Date:            ", c_time(now()), "\n# [ok]\n"
    )
end

"""
    MSA(result::SearchResult; with_query=false)

Multiple alignment of the significant domains to the model, or `nothing` if there are none.
The targets of the search must be sequences. If the query is a sequence, `with_query=true` puts
it in the first row.
"""
MSA(r::SearchResult; with_query::Bool = false, program = r.query isa Sequence ? "phmmer" : "hmmsearch") =
    align_hits(r, program; all_consensus = true, with_query)

function align_hits(r, program; all_consensus::Bool, with_query::Bool = false)
    r.scan && throw(ArgumentError("cannot align hits to different models"))
    abc = r.query.abc::Alphabet
    M = with_query ? length(r.query) : 0
    seqs, traces, names = Vector{UInt8}[], Trace[], String[]
    accs, descs = Union{String, Nothing}[], Union{String, Nothing}[]
    if with_query
        sq = r.query::Sequence
        push!(seqs, sq.residues)
        push!(traces, consensus_trace(length(sq)))
        push!(names, sq.name)
        push!(accs, sq.acc)
        push!(descs, sq.desc)
    end
    for h in r, d in h.domains
        d.included || continue
        a = d.alignment
        M = a.model_length
        push!(seqs, digitize(abc, filter(!=(UInt8('-')), codeunits(a.sequence))))
        push!(traces, Trace(a))
        push!(names, string(h.name, '/', a.seq_from, '-', a.seq_to))
        push!(accs, h.acc)
        push!(descs, string("[subseq from] ", something(h.desc, h.name)))
    end
    isempty(seqs) && return nothing
    msa = align_traces(seqs, names, traces, M, abc; all_consensus, pp_from = with_query ? 2 : 1)
    all(isnothing, accs) || (msa.sqacc = accs)
    all(isnothing, descs) || (msa.sqdesc = descs)
    msa.name, msa.acc, msa.desc = r.query.name, nonempty(r.query.acc), nonempty(r.query.desc)
    msa.author = "$program (HMMER $HMMER_VERSION)"
    return msa
end

"Path of a sequence that matches each node of a model."
function consensus_trace(M::Int)
    tr = Trace()
    append_state!(tr, State.B, 0, 0)
    foreach(k -> append_state!(tr, State.M, k, k), 1:M)
    append_state!(tr, State.E, 0, 0)
    return tr
end

decode_pp(c::UInt8) = c == UInt8('0') ? 0.01f0 : c == UInt8('*') ? 1.0f0 : c == UInt8('.') ? 0.0f0 : Float32((c - UInt8('0')) / 10.0)

function Trace(a::Alignment)
    tr = sizehint!(Trace(), length(a.model) + 6)
    foreach(s -> append_state!(tr, s, 0, 0), (State.S, State.N, State.B))
    k, i = a.hmm_from - 1, 1
    for (m, x, p) in zip(codeunits(a.model), codeunits(a.sequence), codeunits(a.posterior))
        insertion, deletion = m == UInt8('.'), x == UInt8('-')
        k += !insertion
        append_state!(tr, insertion ? State.I : deletion ? State.D : State.M, k, i, decode_pp(p))
        i += !deletion
    end
    foreach(s -> append_state!(tr, s, 0, 0), (State.E, State.C, State.T))
    return tr
end
