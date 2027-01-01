# The reports of the search programs.

const TEXT_WIDTH = 120
const RULE = "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -"

function write_banner(io::IO, program, purpose)
    print(io, "# ", program, " :: ", purpose, "\n# HMMER ", HMMER_VERSION, " (", HMMER_DATE, "); http://hmmer.org/\n",
        "# Copyright (C) 2023 Howard Hughes Medical Institute.\n",
        "# Freely distributed under the BSD open source license.\n", RULE, '\n')
end

# As in C, widths count bytes
padright(s, w) = string(s, " "^max(0, w - ncodeunits(s)))
padleft(s, w) = string(" "^max(0, w - ncodeunits(s)), s)
"At most `n` bytes of `s`, as `%.*s` prints."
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
    isfinite(x) || return isnan(x) ? "nan" : x > 0 ? "inf" : "-inf"
    s = Printf.format(EXPONENT_FORMATS[digits], x)
    mantissa, exponent = split(s, 'e')
    e = parse(Int, exponent)
    trim(s) = '.' in s ? rstrip(rstrip(s, '0'), '.') : s
    -4 <= e < digits || return string(trim(mantissa), 'e', exponent)
    return String(trim(Printf.format(FIXED_FORMATS[digits - e], x)))
end
evalue_string(x) = lpad(general_format(x, 2), 9)
or_dash(s) = isempty(s) ? "-" : s
or_dash(::Nothing) = "-"

"What reports call a hit, a model or a sequence: its accession if `acc`, when it has one."
shown_name(x, acc::Bool)::String = acc && !isempty(something(x.acc, "")) ? x.acc : x.name

"""
    write_results(io, result; acc=false, noali=false, textw=120)

Write a search result in the format of the HMMER programs. Options:
- `acc`: show accessions instead of names, where available
- `noali`: leave out the alignments
- `textw`: maximum width of lines, at least 120; `nothing` for no limit
"""
function write_results(io::IO, r::SearchResult; acc::Bool=false, noali::Bool=false, textw::Union{Integer,Nothing}=TEXT_WIDTH)
    write_query(io, r.query)
    write_targets(io, r, acc, textw)
    print(io, "\n\n")
    write_domains(io, r, acc, noali, textw)
    print(io, "\n\n")
    write_statistics(io, r)
    println(io, "//")
end

write_query(io::IO, hmm::ProfileHMM) = write_query(io, hmm, "M")
write_query(io::IO, sq::Sequence) = write_query(io, sq, "L")
function write_query(io::IO, query, symbol)
    println(io, "Query:       ", query.name, "  [", symbol, "=", length(query), "]")
    isempty(something(query.acc, "")) || println(io, "Accession:   ", query.acc)
    isempty(something(query.desc, "")) || println(io, "Description: ", query.desc)
end

"Space for the description, if other fields take `used` columns."
description_width(textw, used) = isnothing(textw) ? nothing : max(32, textw - used)

function write_targets(io::IO, r::SearchResult, acc::Bool, textw)
    w = max(8, acc ? r.shown_width : r.name_width)
    descw = description_width(textw, w + 61)
    print(io, "Scores for complete sequence", r.scan ? "" : "s", " (score includes all domains):\n",
        "   --- full sequence ---   --- best 1 domain ---    -#dom-\n",
        "    E-value  score  bias    E-value  score  bias    exp  N  ", padright(r.scan ? "Model" : "Sequence", w), " Description\n",
        "    ------- ------ -----    ------- ------ -----   ---- --  ", padright("--------", w), " -----------\n")
    significant = true
    for h in r
        if significant && !h.included
            print(io, "  ------ inclusion threshold ------\n")
            significant = false
        end
        d = h.domains[h.best_domain]
        @printf(io, "  %s %6.1f %5.1f  %s %6.1f %5.1f  %5.1f %2d  %s  %s\n",
            evalue_string(h.evalue), h.score, h.bias, evalue_string(d.i_evalue), d.score, d.bias,
            h.expected_domains, count(d -> d.reported, h.domains), padright(shown_name(h, acc), w), truncated(h.desc, descw))
    end
    isempty(r) && print(io, "\n   [No hits detected that satisfy reporting thresholds]\n")
end

edge(at_edge, c) = at_edge ? c : '.'

function write_domains(io::IO, r::SearchResult, acc::Bool, noali::Bool, textw)
    print(io, "Domain annotation for each ", r.scan ? "model" : "sequence", noali ? "" : " (and alignments)", ":\n")
    for h in r
        name = shown_name(h, acc)
        print(io, ">> ", name, "  ", truncated(h.desc, description_width(textw, ncodeunits(name) + 5)), '\n')
        reported = filter(d -> d.reported, h.domains)
        if isempty(reported)
            print(io, "   [No individual domains that satisfy reporting thresholds (although complete target did)]\n\n")
            continue
        end
        print(io,
            "   #    score  bias  c-Evalue  i-Evalue hmmfrom  hmm to    alifrom  ali to    envfrom  env to     acc\n",
            " ---   ------ ----- --------- --------- ------- -------    ------- -------    ------- -------    ----\n")
        for (n, d) in enumerate(reported)
            a = d.alignment
            @printf(io, " %3d %c %6.1f %5.1f %s %s %7d %7d %c%c %7d %7d %c%c %7d %7d %c%c %4.2f\n",
                n, d.included ? '!' : '?', d.score, d.bias, evalue_string(d.c_evalue), evalue_string(d.i_evalue),
                a.hmm_from, a.hmm_to, edge(a.hmm_from == 1, '['), edge(a.hmm_to == a.model_length, ']'),
                a.seq_from, a.seq_to, edge(a.seq_from == 1, '['), edge(a.seq_to == a.seq_length, ']'),
                d.env_from, d.env_to, edge(d.env_from == 1, '['), edge(d.env_to == a.seq_length, ']'), d.accuracy)
        end
        println(io)
        noali && continue
        print(io, "  Alignments for each domain:\n")
        for (n, d) in enumerate(reported)
            @printf(io, "  == domain %d  score: %.1f bits;  conditional E-value: %s\n", n, d.score, general_format(d.c_evalue, 2))
            hmm_name, seq_name = acc ? alignment_accessions(r, h, d.alignment) : (d.alignment.hmm_name, d.alignment.seq_name)
            write_alignment(io, d.alignment, textw; hmm_name, seq_name)
            println(io)
        end
    end
    isempty(r) && print(io, "\n   [No targets detected that satisfy reporting thresholds]\n")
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

function write_alignment(io::IO, a::Alignment, width::Union{Integer,Nothing}; hmm_name=a.hmm_name, seq_name=a.seq_name)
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
        part(line) = String(codeunits(line)[cols])
        from > 1 && println(io)
        nk = count(!=(UInt8('.')), view(codeunits(a.model), cols))
        ni = count(!=(UInt8('-')), view(codeunits(a.sequence), cols))
        isnothing(a.cs) || println(io, margin, ' ', part(a.cs), " CS")
        isnothing(a.rf) || println(io, margin, ' ', part(a.rf), " RF")
        println(io, "  ", padleft(hmm_name, namew), ' ', lpad(k, coordw), ' ', part(a.model), ' ', rpad(k + nk - 1, coordw))
        println(io, margin, ' ', part(a.match))
        first, last = ni > 0 ? (lpad(i, coordw), rpad(i + step * (ni - 1), coordw)) : (lpad('-', coordw), lpad('-', coordw))
        println(io, "  ", padleft(seq_name, namew), ' ', first, ' ', part(a.sequence), ' ', last)
        println(io, margin, ' ', part(a.posterior), " PP")
        k += nk
        i += step * ni
    end
end
Base.show(io::IO, ::MIME"text/plain", a::Alignment) = write_alignment(io, a, max(displaysize(io)[2], 40))
Base.show(io::IO, a::Alignment) = print(io, "Alignment(", repr(a.hmm_name), ", ", repr(a.seq_name), ", ", length(a), " columns)")

function time_string(seconds)
    hundredths = floor(Int, seconds * 100)
    s, cs = divrem(hundredths, 100)
    return @sprintf("%02d:%02d:%02d.%02d", s ÷ 3600, s ÷ 60 % 60, s % 60, cs)
end

function write_statistics(io::IO, r::SearchResult)
    c = r.counts
    print(io, "Internal pipeline statistics summary:\n-------------------------------------\n")
    if r.scan
        @printf(io, "Query sequence(s):           %15d  (%d residues searched)\n", c.sequences, c.residues)
        @printf(io, "Target model(s):             %15d  (%d nodes)\n", c.models, c.nodes)
    else
        @printf(io, "Query model(s):              %15d  (%d nodes)\n", c.models, c.nodes)
        @printf(io, "Target sequences:            %15d  (%d residues searched)\n", c.sequences, c.residues)
    end
    ntargets = r.scan ? c.models : c.sequences
    o = r.options
    for (name, n, p) in (("MSV", c.msv, o.F1), ("bias", c.bias, o.F1), ("Vit", c.viterbi, o.F2), ("Fwd", c.forward, o.F3))
        @printf(io, "Passed %s filter:%s%15d  (%s); expected %.1f (%s)\n",
            name, " "^(14 - length(name)), n, general_format(n / ntargets, 6), p * ntargets, general_format(p, 6))
    end
    @printf(io, "Initial search space (Z):    %15.0f  %s\n", r.Z, isnothing(o.Z) ? "[actual number of targets]" : "[as set by --Z on cmdline]")
    @printf(io, "Domain search space  (domZ): %15.0f  %s\n", r.domZ, isnothing(o.domZ) ? "[number of targets reported over threshold]" : "[as set by --domZ on cmdline]")
    @printf(io, "# CPU time: %.2fu 0.00s %s Elapsed: %s\n", r.cpu_seconds, time_string(r.cpu_seconds), time_string(r.elapsed_seconds))
    @printf(io, "# Mc/sec: %.2f\n", c.residues * Float64(c.nodes) / (r.elapsed_seconds * 1.0e6))
end

"""
    write_target_table(io, result; header=true)

Write the hits of a search as a table, in the format of the option `--tblout` of HMMER programs.
"""
function write_target_table(io::IO, r::SearchResult; header::Bool=true)
    qw, tw = max(20, ncodeunits(r.query.name)), max(20, r.name_width)
    qaw, taw = max(10, ncodeunits(something(r.query.acc, ""))), max(10, r.acc_width)
    if header
        print(io, '#', " "^(tw + qw + taw + qaw + 2), " --- full sequence ---- --- best 1 domain ---- --- domain number estimation ----\n")
        print(io, '#', padright(" target name", tw - 1), ' ', padright("accession", taw), ' ', padright("query name", qw), ' ', padright("accession", qaw),
            "   E-value  score  bias   E-value  score  bias   exp reg clu  ov env dom rep inc description of target\n")
        print(io, '#', padleft("-"^19, tw - 1), ' ', padleft("-"^10, taw), ' ', padleft("-"^20, qw), ' ', padleft("-"^10, qaw),
            " --------- ------ ----- --------- ------ -----   --- --- --- --- --- --- --- --- ---------------------\n")
    end
    for h in r
        d = h.domains[h.best_domain]
        @printf(io, "%s %s %s %s %s %6.1f %5.1f %s %6.1f %5.1f %5.1f %3d %3d %3d %3d %3d %3d %3d %s\n",
            padright(h.name, tw), padright(or_dash(h.acc), taw), padright(r.query.name, qw), padright(or_dash(r.query.acc), qaw),
            evalue_string(h.evalue), h.score, h.bias, evalue_string(d.i_evalue), d.score, d.bias, h.expected_domains,
            h.nregions, h.nclustered, h.noverlaps, h.nenvelopes, length(h.domains),
            count(d -> d.reported, h.domains), count(d -> d.included, h.domains), or_dash(h.desc))
    end
end

"""
    write_domain_table(io, result; header=true)

Write the domains found in a search as a table, in the format of the option `--domtblout` of
HMMER programs.
"""
function write_domain_table(io::IO, r::SearchResult; header::Bool=true)
    qw, tw = max(20, ncodeunits(r.query.name)), max(20, r.name_width)
    qaw, taw = max(10, ncodeunits(something(r.query.acc, ""))), max(10, r.acc_width)
    if header
        print(io, '#', " "^(tw + qw + taw + qaw + 14), "  --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord\n")
        print(io, '#', padright(" target name", tw - 1), ' ', padright("accession", taw), "  tlen ", padright("query name", qw), ' ', padright("accession", qaw),
            "  qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target\n")
        print(io, '#', padleft("-"^19, tw - 1), ' ', padleft("-"^10, taw), " ----- ", padleft("-"^20, qw), ' ', padleft("-"^10, qaw),
            " ----- --------- ------ ----- --- --- --------- --------- ------ ----- ----- ----- ----- ----- ----- ----- ---- ---------------------\n")
    end
    for h in r
        reported = filter(d -> d.reported, h.domains)
        for (n, d) in enumerate(reported)
            a = d.alignment
            tlen, qlen = r.scan ? (a.model_length, a.seq_length) : (a.seq_length, a.model_length)
            @printf(io, "%s %s %5d %s %s %5d %s %6.1f %5.1f %3d %3d %s %s %6.1f %5.1f %5d %5d %5d %5d %5d %5d %4.2f %s\n",
                padright(h.name, tw), padright(or_dash(h.acc), taw), tlen, padright(r.query.name, qw), padright(or_dash(r.query.acc), qaw), qlen,
                evalue_string(h.evalue), h.score, h.bias, n, length(reported), evalue_string(d.c_evalue), evalue_string(d.i_evalue), d.score, d.bias,
                a.hmm_from, a.hmm_to, a.seq_from, a.seq_to, d.env_from, d.env_to, d.accuracy, or_dash(h.desc))
        end
    end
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
    for h in r
        @printf(io, "%s  %6.1f %s %3d %5.1f %5.1f    %s\n",
            padright(h.name, w), h.score, evalue_string(h.evalue), length(h.domains), h.expected_domains, h.bias, or_dash(h.desc))
    end
    domains = [(h, n, d) for h in r for (n, d) in enumerate(Iterators.filter(d -> d.reported, h.domains))]
    function before((h1, _, a), (h2, _, b))
        x, y = sort_key(a, r.options), sort_key(b, r.options)
        x == y || return x > y
        return h1.name == h2.name ? a.alignment.seq_from < b.alignment.seq_from : h1.name < h2.name
    end
    sort!(domains; lt=before)
    print(io, "\n# Domain scores\n# -------------\n#\n")
    print(io, "# ", padright(" name", w - 1), "   bits   E-value   hit  bias env-st env-en ali-st ali-en hmm-st hmm-en     description\n")
    print(io, "# ", padleft("-"^19, w - 1), " ------ --------- ----- ----- ------ ------ ------ ------ ------ ------      ---------------------\n")
    for (h, n, d) in domains
        a = d.alignment
        @printf(io, "%s  %6.1f %s %5d %5.1f %6d %6d %6d %6d %6d %6d     %s\n",
            padright(h.name, w), d.score, evalue_string(d.i_evalue), n, d.bias,
            d.env_from, d.env_to, a.seq_from, a.seq_to, a.hmm_from, a.hmm_to, or_dash(h.desc))
    end
end

"The comments at the end of a table. `mode` is `SEARCH` or `SCAN`."
function write_table_tail(io::IO, program, mode, query, target, command)
    print(io, "#\n# Program:         ", program, "\n# Version:         ", HMMER_VERSION, " (", HMMER_DATE, ")\n",
        "# Pipeline mode:   ", mode, "\n# Query file:      ", query, "\n# Target file:     ", target,
        "\n# Option settings: ", command, "\n# Current dir:     ", pwd(), "\n# Date:            ", c_time(now()), "\n# [ok]\n")
end

"""
    MSA(result::SearchResult)

Multiple alignment of the significant domains to the model, or `nothing` if there are none.
The targets of the search must be sequences.
"""
MSA(r::SearchResult; program="hmmsearch") = align_hits(r, program; all_consensus=true)

function align_hits(r, program; all_consensus::Bool)
    r.scan && throw(ArgumentError("cannot align hits to different models"))
    abc = r.query.abc::Alphabet
    M = 0
    seqs, traces, names = Vector{UInt8}[], Trace[], String[]
    accs, descs = Union{String,Nothing}[], Union{String,Nothing}[]
    for h in r, d in h.domains
        d.included || continue
        a = d.alignment
        M = a.model_length
        push!(seqs, digitize(abc, filter(!=(UInt8('-')), codeunits(a.sequence))))
        push!(traces, Trace(a))
        push!(names, string(h.name, '/', a.seq_from, '-', a.seq_to))
        push!(accs, isempty(h.acc) ? nothing : h.acc)
        push!(descs, string("[subseq from] ", isempty(h.desc) ? h.name : h.desc))
    end
    isempty(seqs) && return nothing
    msa = align_traces(seqs, names, traces, M, abc; all_consensus, haspp=true)
    all(isnothing, accs) || (msa.sqacc = accs)
    msa.sqdesc = descs
    nonempty(s) = isnothing(s) || isempty(s) ? nothing : s
    msa.name, msa.acc, msa.desc = r.query.name, nonempty(r.query.acc), nonempty(r.query.desc)
    msa.author = "$program (HMMER $HMMER_VERSION)"
    return msa
end

decode_pp(c::UInt8) = c == UInt8('0') ? 0.01f0 : c == UInt8('*') ? 1f0 : c == UInt8('.') ? 0f0 : Float32((c - UInt8('0')) / 10.0)

function Trace(a::Alignment)
    tr = Trace()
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
