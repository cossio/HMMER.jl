# The reports that nhmmer writes.

query_name(r::DNASearchResult) = r.hmm.name
query_acc(r::DNASearchResult) = r.hmm.acc

# A width of `nothing` is no limit
description(h::Hit, width) = isnothing(width) ? h.desc : truncated(h.desc, max(32, width))
less(::Nothing, n) = nothing
less(width::Int, n) = width - n

"""
    write_results(io, result::DNASearchResult; acc=false, noali=false, textw=120)

Write the result of a DNA search in the format of `nhmmer`. With `acc`, accessions are shown
instead of names where there are any; with `noali`, alignments are left out. `textw` is the
width of the text, or `nothing` for no limit.
"""
function write_results(io::IO, r::DNASearchResult; acc::Bool=false, noali::Bool=false, textw::Union{Int,Nothing}=TEXT_WIDTH)
    hmm = r.hmm
    println(io, "Query:       ", hmm.name, "  [M=", hmm.M, "]")
    isnothing(hmm.acc) || println(io, "Accession:   ", hmm.acc)
    isnothing(hmm.desc) || println(io, "Description: ", hmm.desc)
    write_hit_list(io, r, acc, textw)
    print(io, "\n\n")
    write_hit_details(io, r, acc, noali, textw)
    print(io, "\n\n")
    write_statistics(io, r)
    println(io, "//")
end

function write_hit_list(io::IO, r::DNASearchResult, acc::Bool, textw)
    w = max(8, acc ? r.widths.shown : r.widths.name)
    posw = max(6, r.widths.position)
    print(io, "Scores for complete hits:\n")
    for (e, sc, bias, name, from, to, desc) in (
        ("E-value", " score", " bias", "Sequence", "start", "end", "Description"),
        ("-------", "------", "-----", "--------", "-----", "-----", "-----------"),
    )
        println(io, "  ", lpad(e, 9), ' ', sc, ' ', bias, "  ", padright(name, w), ' ', lpad(from, posw), ' ', lpad(to, posw), "  ", desc)
    end
    significant = true
    for h in r
        if significant && !h.included
            print(io, "  ------ inclusion threshold ------\n")
            significant = false
        end
        a = h.domains[1].alignment
        @printf(io, "  %s %6.1f %5.1f  %s %s %s  %s\n", evalue_string(h.evalue), h.score, h.bias, padright(shown_name(h, acc), w),
            lpad(a.seq_from, posw), lpad(a.seq_to, posw), description(h, less(textw, w + 2posw + 32)))
    end
    isempty(r) && print(io, "\n   [No hits detected that satisfy reporting thresholds]\n")
end

function write_hit_details(io::IO, r::DNASearchResult, acc::Bool, noali::Bool, textw)
    println(io, "Annotation for each hit ", noali ? "" : " (and alignments)", ":")
    for h in r
        name = shown_name(h, acc)
        println(io, ">> ", name, "  ", description(h, less(textw, ncodeunits(name) + 5)))
        print(io,
            "    score  bias    Evalue   hmmfrom    hmm to     alifrom    ali to      envfrom    env to       sq len      acc\n",
            "   ------ ----- ---------   -------   -------    --------- ---------    --------- ---------    ---------    ----\n")
        d = h.domains[1]
        a = d.alignment
        L = h.seq_length
        @printf(io, " %c %6.1f %5.1f %s %9d %9d %c%c %9d %9d %c%c %9d %9d %c%c %9d    %4.2f\n",
            d.included ? '!' : '?', d.score, d.bias, evalue_string(h.evalue),
            a.hmm_from, a.hmm_to, edge(a.hmm_from == 1, '['), edge(a.hmm_to == a.model_length, ']'),
            a.seq_from, a.seq_to, edge(a.seq_from == 1, '['), edge(a.seq_to == L, ']'),
            d.env_from, d.env_to, edge(d.env_from == 1, '['), edge(d.env_to == L, ']'), L, d.accuracy)
        if !noali
            @printf(io, "\n  Alignment:\n  score: %.1f bits\n", d.score)
            write_alignment(io, a, something(textw, typemax(Int32)); hmm_name=acc ? something(r.hmm.acc, a.hmm_name) : a.hmm_name, seq_name=name)
        end
        println(io)
    end
    isempty(r) && print(io, "\n   [No targets detected that satisfy reporting thresholds]\n")
end

function write_statistics(io::IO, r::DNASearchResult)
    c, o = r.counts, r.options
    print(io, "Internal pipeline statistics summary:\n-------------------------------------\n")
    @printf(io, "Query model(s):              %15d  (%d nodes)\n", 1, r.hmm.M)
    @printf(io, "Target sequences:            %15d  (%d residues searched)\n", c.sequences, c.residues)
    fraction(n) = general_format(n / c.residues, 3)
    for (name, n, p) in (("SSV", c.msv, o.F1), ("bias", c.bias, o.F1), ("Vit", c.viterbi, o.F2), ("Fwd", c.forward, o.F3))
        @printf(io, "%s%15d  (%s); expected (%s)\n", padright("Residues passing $name filter:", 29), n, fraction(n), general_format(p, 3))
    end
    covered = sum(h -> last(span(h)) - first(span(h)) + 1, r; init=0)
    @printf(io, "Total number of hits:        %15d  (%s)\n", length(r), fraction(covered))
    @printf(io, "# CPU time: %.2fu 0.00s %s Elapsed: %s\n", r.cpu_seconds, time_string(r.cpu_seconds), time_string(r.elapsed_seconds))
    @printf(io, "# Mc/sec: %.2f\n", c.residues * Float64(r.hmm.M) / (r.elapsed_seconds * 1.0e6))
end

strand_field(h::Hit) = forward_strand(h) ? "   +  " : "   -  "

"""
    write_target_table(io, result::DNASearchResult; header=true)

Write the hits of a DNA search as a table, in the format of `nhmmer --tblout`.
"""
function write_target_table(io::IO, r::DNASearchResult; header::Bool=true)
    name, acc = query_name(r), something(query_acc(r), "")
    qw, tw = max(20, ncodeunits(name)), max(20, r.widths.name)
    qaw, taw = max(10, ncodeunits(acc)), max(10, r.widths.acc)
    posw = max(7, r.widths.position)
    columns = ("alifrom", "ali to", "envfrom", "env to", "sq len")
    if header
        print(io, '#', padright(" target name", tw - 1), ' ', padright("accession", taw), ' ', padright("query name", qw), ' ', padright("accession", qaw),
            " hmmfrom hmm to", (" " * lpad(c, posw) for c in columns)..., " strand   E-value  score  bias  description of target\n")
        print(io, '#', padleft("-"^19, tw - 1), ' ', padleft("-"^10, taw), ' ', padleft("-"^20, qw), ' ', padleft("-"^10, qaw),
            " ------- -------", (" " * lpad("-"^7, posw) for _ in columns)..., " ------ --------- ------ ----- ---------------------\n")
    end
    for h in r
        d = h.domains[1]
        a = d.alignment
        @printf(io, "%s %s %s %s %7d %7d %s %s %s %s %s %s %s %6.1f %5.1f  %s\n",
            padright(h.name, tw), padright(or_dash(h.acc), taw), padright(name, qw), padright(or_dash(acc), qaw), a.hmm_from, a.hmm_to,
            (lpad(x, posw) for x in (a.seq_from, a.seq_to, d.env_from, d.env_to, h.seq_length))...,
            strand_field(h), evalue_string(h.evalue), h.score, h.bias, or_dash(h.desc))
    end
end

"""
    write_dfam_table(io, result)

Write the hits of a DNA search as a table, in the format of `nhmmer --dfamtblout`.
"""
function write_dfam_table(io::IO, r::DNASearchResult)
    name = query_name(r)
    qw, tw, aw = max(20, ncodeunits(name)), max(20, r.widths.name), max(20, r.widths.acc)
    posw = max(7, r.widths.position)
    columns = ("ali-st", "ali-en", "env-st", "env-en", "sq-len")
    print(io, "# hit scores\n# ----------\n#\n")
    print(io, "# ", padright("target name", tw - 1), ' ', padright("acc", aw), ' ', padright("query name", qw),
        "   bits   e-value  bias  hmm-st  hmm-en strand", (" " * lpad(c, posw) for c in columns)..., "   description of target\n")
    print(io, "# ", padright("-"^19, tw - 1), ' ', padright("-"^19, aw), ' ', padright("-"^19, qw),
        " ------ --------- ----- ------- ------- ------", (" " * lpad("-"^7, posw) for _ in columns)..., "   ---------------------\n")
    for h in r
        d = h.domains[1]
        a = d.alignment
        @printf(io, "%s  %s %s %6.1f %s %5.1f %7d %7d %s %s %s %s %s %s   %s\n",
            padright(h.name, tw), padright(or_dash(query_acc(r)), aw), padright(name, qw), h.score, evalue_string(h.evalue), h.bias,
            a.hmm_from, a.hmm_to, strand_field(h), (lpad(x, posw) for x in (a.seq_from, a.seq_to, d.env_from, d.env_to, h.seq_length))..., or_dash(h.desc))
    end
end

"""
    alignment_scores(hmm, alignment) -> Vector{Float64}

What each column of an [`Alignment`](@ref) to the model `hmm` contributes to the score, in bits.
The cost of a run of insertions or deletions is on its last column, and the others are `-Inf`.
"""
alignment_scores(hmm::ProfileHMM, a::Alignment) = alignment_scores(SearchProfile(hmm, Background(hmm.abc)), a)
function alignment_scores(p::SearchProfile, a::Alignment)
    cost(t, k) = log(Float64(transition(p, t, k)))
    scores = fill(-Inf, length(a))
    model, sequence = codeunits(a.model), codeunits(a.sequence)
    k = a.hmm_from - 1
    c = 1
    while c <= length(a)
        insertion, deletion = model[c] == UInt8('.'), sequence[c] == UInt8('-')
        if insertion
            sc = Float32(cost(T_MI, k))
            while c < length(a) && model[c + 1] == UInt8('.')
                sc = Float32(sc + cost(T_II, k))
                c += 1
            end
            sc = Float32(sc + (cost(T_IM, k + 1) - cost(T_MM, k + 1)))
        elseif deletion
            sc = Float32(cost(T_MD, k))
            k += 1
            while c < length(a) && sequence[c + 1] == UInt8('-')
                sc = Float32(sc + cost(T_DD, k))
                k += 1
                c += 1
            end
            sc = Float32(sc + (cost(T_DM, k + 1) - cost(T_MM, k + 1)))
        else
            k += 1
            sc = log32(match_odds(p, k, p.abc.inmap[sequence[c] + 1]))
            k == 1 || (sc = Float32(sc + cost(T_MM, k))) # paths through M are the reference
        end
        scores[c] = sc * LOG2R
        c += 1
    end
    return scores
end

"""
    write_alignment_scores(io, result)

Write what each column of the alignments contributes to the score, as `nhmmer --aliscoresout`.
"""
function write_alignment_scores(io::IO, r::DNASearchResult)
    isempty(r) && return
    p = SearchProfile(r.hmm, Background(r.hmm.abc))
    for h in r
        a = h.domains[1].alignment
        print(io, r.hmm.name, ' ', h.name, ' ', a.seq_from, ' ', a.seq_to, " :")
        for sc in alignment_scores(p, a)
            sc == -Inf ? print(io, " >") : @printf(io, " %.3f", sc)
        end
        println(io)
    end
end

MSA(r::DNASearchResult) = significant_alignment(r, "nhmmer")
