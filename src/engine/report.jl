# The reports that hmmsearch writes.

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
truncated(s::String, n::Int) = ncodeunits(s) <= n ? s : String(codeunits(s)[1:n])

"""
Format `x` with `digits` significant digits, as C's `%g` does. (Julia's `%g` chooses the
notation before rounding: it prints 9.99e-5 as `1e-04` rather than `0.0001`.)
"""
function general_format(x::Real, digits::Int)
    isfinite(x) || return isnan(x) ? "nan" : x > 0 ? "inf" : "-inf"
    s = Printf.format(Printf.Format("%.$(digits - 1)e"), x)
    mantissa, exponent = split(s, 'e')
    e = parse(Int, exponent)
    trim(s) = '.' in s ? rstrip(rstrip(s, '0'), '.') : s
    -4 <= e < digits || return string(trim(mantissa), 'e', exponent)
    return String(trim(Printf.format(Printf.Format("%.$(digits - 1 - e)f"), x)))
end
evalue_string(x) = lpad(general_format(x, 2), 9)
or_dash(s) = isempty(s) ? "-" : s
or_dash(::Nothing) = "-"

"""
    write_results(io, result)

Write a search result in the format of `hmmsearch`.
"""
function write_results(io::IO, r::SearchResult)
    hmm = r.hmm
    println(io, "Query:       ", hmm.name, "  [M=", hmm.M, "]")
    isnothing(hmm.acc) || println(io, "Accession:   ", hmm.acc)
    isnothing(hmm.desc) || println(io, "Description: ", hmm.desc)
    write_targets(io, r)
    print(io, "\n\n")
    write_domains(io, r)
    print(io, "\n\n")
    write_statistics(io, r)
    println(io, "//")
end

function write_targets(io::IO, r::SearchResult)
    w = max(8, r.name_width)
    descw = max(32, TEXT_WIDTH - w - 61)
    print(io, "Scores for complete sequences (score includes all domains):\n",
        "   --- full sequence ---   --- best 1 domain ---    -#dom-\n",
        "    E-value  score  bias    E-value  score  bias    exp  N  ", padright("Sequence", w), " Description\n",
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
            h.expected_domains, count(d -> d.reported, h.domains), padright(h.name, w), truncated(h.desc, descw))
    end
    isempty(r) && print(io, "\n   [No hits detected that satisfy reporting thresholds]\n")
end

edge(at_edge, c) = at_edge ? c : '.'

function write_domains(io::IO, r::SearchResult)
    print(io, "Domain annotation for each sequence (and alignments):\n")
    for h in r
        print(io, ">> ", h.name, "  ", truncated(h.desc, max(32, TEXT_WIDTH - ncodeunits(h.name) - 5)), '\n')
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
        print(io, "\n  Alignments for each domain:\n")
        for (n, d) in enumerate(reported)
            @printf(io, "  == domain %d  score: %.1f bits;  conditional E-value: %s\n", n, d.score, general_format(d.c_evalue, 2))
            write_alignment(io, d.alignment)
            println(io)
        end
    end
    isempty(r) && print(io, "\n   [No targets detected that satisfy reporting thresholds]\n")
end

function write_alignment(io::IO, a::Alignment, width::Integer=TEXT_WIDTH; hmm_name=a.hmm_name, seq_name=a.seq_name)
    namew = max(ncodeunits(hmm_name), ncodeunits(seq_name))
    step = a.seq_from < a.seq_to ? 1 : -1 # on the reverse strand, coordinates decrease
    coordw = maximum(ndigits, (a.hmm_from, a.hmm_to, a.seq_from, a.seq_to))
    n = length(a)
    block = width - namew - 2coordw - 5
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
    @printf(io, "Query model(s):              %15d  (%d nodes)\n", 1, r.hmm.M)
    @printf(io, "Target sequences:            %15d  (%d residues searched)\n", c.sequences, c.residues)
    for (name, n, p) in (("MSV", c.msv, MSV_THRESHOLD), ("bias", c.bias, MSV_THRESHOLD), ("Vit", c.viterbi, VITERBI_THRESHOLD), ("Fwd", c.forward, FORWARD_THRESHOLD))
        @printf(io, "Passed %s filter:%s%15d  (%s); expected %.1f (%s)\n",
            name, " "^(14 - length(name)), n, general_format(n / c.sequences, 6), p * c.sequences, general_format(p, 6))
    end
    @printf(io, "Initial search space (Z):    %15.0f  %s\n", r.Z, isnothing(r.options.Z) ? "[actual number of targets]" : "[as set by --Z on cmdline]")
    @printf(io, "Domain search space  (domZ): %15.0f  [number of targets reported over threshold]\n", r.domZ)
    @printf(io, "# CPU time: %.2fu 0.00s %s Elapsed: %s\n", r.cpu_seconds, time_string(r.cpu_seconds), time_string(r.elapsed_seconds))
    @printf(io, "# Mc/sec: %.2f\n", c.residues * Float64(r.hmm.M) / (r.elapsed_seconds * 1.0e6))
end

"""
    write_target_table(io, result; header=true)

Write the hits of a search as a table, in the format of `hmmsearch --tblout`.
"""
function write_target_table(io::IO, r::SearchResult; header::Bool=true)
    qw, tw = max(20, ncodeunits(r.hmm.name)), max(20, r.name_width)
    qaw, taw = max(10, ncodeunits(something(r.hmm.acc, ""))), max(10, r.acc_width)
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
            padright(h.name, tw), padright(or_dash(h.acc), taw), padright(r.hmm.name, qw), padright(or_dash(r.hmm.acc), qaw),
            evalue_string(h.evalue), h.score, h.bias, evalue_string(d.i_evalue), d.score, d.bias, h.expected_domains,
            h.nregions, h.nclustered, h.noverlaps, h.nenvelopes, length(h.domains),
            count(d -> d.reported, h.domains), count(d -> d.included, h.domains), or_dash(h.desc))
    end
end

"""
    write_domain_table(io, result; header=true)

Write the domains found in a search as a table, in the format of `hmmsearch --domtblout`.
"""
function write_domain_table(io::IO, r::SearchResult; header::Bool=true)
    qw, tw = max(20, ncodeunits(r.hmm.name)), max(20, r.name_width)
    qaw, taw = max(10, ncodeunits(something(r.hmm.acc, ""))), max(10, r.acc_width)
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
            @printf(io, "%s %s %5d %s %s %5d %s %6.1f %5.1f %3d %3d %s %s %6.1f %5.1f %5d %5d %5d %5d %5d %5d %4.2f %s\n",
                padright(h.name, tw), padright(or_dash(h.acc), taw), a.seq_length, padright(r.hmm.name, qw), padright(or_dash(r.hmm.acc), qaw), a.model_length,
                evalue_string(h.evalue), h.score, h.bias, n, length(reported), evalue_string(d.c_evalue), evalue_string(d.i_evalue), d.score, d.bias,
                a.hmm_from, a.hmm_to, a.seq_from, a.seq_to, d.env_from, d.env_to, d.accuracy, or_dash(h.desc))
        end
    end
end

"The comments at the end of a table."
function write_table_tail(io::IO, hmmfile, seqdb, command; program="hmmsearch", mode="SEARCH")
    print(io, "#\n# Program:         ", program, "\n# Version:         ", HMMER_VERSION, " (", HMMER_DATE, ")\n",
        "# Pipeline mode:   ", mode, "\n# Query file:      ", hmmfile, "\n# Target file:     ", seqdb,
        "\n# Option settings: ", command, "\n# Current dir:     ", pwd(), "\n# Date:            ", c_time(now()), "\n# [ok]\n")
end

"""
    MSA(result::SearchResult)

Multiple alignment of the significant domains to the model, or `nothing` if there are none.
"""
MSA(r::SearchResult) = significant_alignment(r, "hmmsearch")

function significant_alignment(r, program)
    abc = r.hmm.abc
    seqs, traces, names = Vector{UInt8}[], Trace[], String[]
    accs, descs = Union{String,Nothing}[], Union{String,Nothing}[]
    for h in r, d in h.domains
        d.included || continue
        a = d.alignment
        push!(seqs, digitize(abc, filter(!=(UInt8('-')), codeunits(a.sequence))))
        push!(traces, Trace(a))
        push!(names, string(h.name, '/', a.seq_from, '-', a.seq_to))
        push!(accs, isempty(h.acc) ? nothing : h.acc)
        push!(descs, string("[subseq from] ", isempty(h.desc) ? h.name : h.desc))
    end
    isempty(seqs) && return nothing
    msa = align_traces(seqs, names, traces, r.hmm.M, abc; all_consensus=true, haspp=true)
    all(isnothing, accs) || (msa.sqacc = accs)
    msa.sqdesc = descs
    msa.name, msa.acc, msa.desc = r.hmm.name, r.hmm.acc, r.hmm.desc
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
