# The reports that nhmmer writes.

"""
    write_results(io, result::DNASearchResult; acc=false, noali=false, textw=120)

Write the result of a DNA search in the format of `nhmmer`. With `acc`, accessions are shown
instead of names where there are any; with `noali`, alignments are left out. `textw` is the
width of the text, or `nothing` for no limit.
"""
function write_results(io::IO, r::DNASearchResult; acc::Bool=false, noali::Bool=false, textw::Union{Integer,Nothing}=TEXT_WIDTH)
    write_query(io, r.query)
    write_hit_list(io, r, acc, textw)
    print(io, "\n\n")
    write_hit_details(io, r, acc, noali, textw)
    print(io, "\n\n")
    write_statistics(io, r)
    println(io, "//")
end

function write_hit_list(io::IO, r::DNASearchResult, acc::Bool, textw)
    w = max(8, acc ? r.shown_width : r.name_width)
    posw = max(6, r.position_width)
    print(io, "Scores for complete hit", r.scan ? "" : "s", ":\n")
    for (e, sc, bias, name, from, to, desc) in (
        ("E-value", " score", " bias", r.scan ? "Model" : "Sequence", "start", "end", "Description"),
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
        @printf(io, "  %s %6.1f %5.1f  %s %s %s %s\n", evalue_string(h.evalue), h.score, h.bias, padright(shown_name(h, acc), w),
            lpad(a.seq_from, posw), lpad(a.seq_to, posw), truncated(h.desc, description_width(textw, w + 2posw + 32)))
    end
    isempty(r) && print(io, "\n   [No hits detected that satisfy reporting thresholds]\n")
end

"What reports give as the length of the target, which HMMER also uses to tell if the hit reaches its end."
target_length(r::DNASearchResult, a::Alignment) = r.scan ? a.model_length : a.seq_length

function write_hit_details(io::IO, r::DNASearchResult, acc::Bool, noali::Bool, textw)
    println(io, "Annotation for each hit ", noali ? "" : " (and alignments)", ":")
    for h in r
        name = shown_name(h, acc)
        println(io, ">> ", name, "  ", truncated(h.desc, description_width(textw, ncodeunits(name) + 5)))
        print(io,
            "    score  bias    Evalue   hmmfrom    hmm to     alifrom    ali to      envfrom    env to      ", r.scan ? "mod len " : " sq len ", "     acc\n",
            "   ------ ----- ---------   -------   -------    --------- ---------    --------- ---------    ---------    ----\n")
        d = h.domains[1]
        a = d.alignment
        L = target_length(r, a)
        @printf(io, " %c %6.1f %5.1f %s %9d %9d %c%c %9d %9d %c%c %9d %9d %c%c %9d    %4.2f\n",
            d.included ? '!' : '?', d.score, d.bias, evalue_string(h.evalue),
            a.hmm_from, a.hmm_to, edge(a.hmm_from == 1, '['), edge(a.hmm_to == a.model_length, ']'),
            a.seq_from, a.seq_to, edge(a.seq_from == 1, '['), edge(a.seq_to == L, ']'),
            d.env_from, d.env_to, edge(d.env_from == 1, '['), edge(d.env_to == L, ']'), L, d.accuracy)
        if !noali
            @printf(io, "\n  Alignment:\n  score: %.1f bits\n", d.score)
            hmm_name, seq_name = acc ? alignment_accessions(r, h, a) : (a.hmm_name, a.seq_name)
            write_alignment(io, a, textw; hmm_name, seq_name)
        end
        println(io)
    end
    isempty(r) && print(io, "\n   [No targets detected that satisfy reporting thresholds]\n")
end

function write_statistics(io::IO, r::DNASearchResult)
    c, o = r.counts, r.options
    print(io, "Internal pipeline statistics summary:\n-------------------------------------\n")
    if r.scan
        @printf(io, "Query sequence(s):           %15d  (%d residues searched)\n", c.sequences, c.residues)
        @printf(io, "Target model(s):             %15d  (%d nodes)\n", c.models, c.nodes)
    else
        @printf(io, "Query model(s):              %15d  (%d nodes)\n", c.models, c.nodes)
        @printf(io, "Target sequences:            %15d  (%d residues searched)\n", c.sequences, c.residues)
    end
    fraction(n) = general_format(n / (c.residues * c.models), 3)
    for (name, n, p) in (("SSV", c.msv, o.F1), ("bias", c.bias, o.F1), ("Vit", c.viterbi, o.F2), ("Fwd", c.forward, o.F3))
        @printf(io, "%s%15d  (%s); expected (%s)\n", padright("Residues passing $name filter:", 29), n, fraction(n), general_format(p, 3))
    end
    covered = sum(h -> last(span(h)) - first(span(h)) + 1, r; init=0)
    @printf(io, "Total number of hits:        %15d  (%s)\n", length(r), fraction(covered))
    @printf(io, "# CPU time: %.2fu 0.00s %s Elapsed: %s\n", r.cpu_seconds, time_string(r.cpu_seconds), time_string(r.elapsed_seconds))
    @printf(io, "# Mc/sec: %.2f\n", c.residues * Float64(c.nodes) / (r.elapsed_seconds * 1.0e6))
end

strand_field(h::Hit) = forward_strand(h) ? "   +  " : "   -  "

"""
    write_target_table(io, result::DNASearchResult; header=true)

Write the hits of a DNA search as a table, in the format of `nhmmer --tblout`.
"""
function write_target_table(io::IO, r::DNASearchResult; header::Bool=true)
    name, acc = r.query.name, something(r.query.acc, "")
    qw, tw = max(20, ncodeunits(name)), max(20, r.name_width)
    qaw, taw = max(10, ncodeunits(acc)), max(10, r.acc_width)
    posw = max(7, r.position_width)
    columns = ("alifrom", "ali to", "envfrom", "env to", r.scan ? "modlen" : "sq len")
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
            (lpad(x, posw) for x in (a.seq_from, a.seq_to, d.env_from, d.env_to, target_length(r, a)))...,
            strand_field(h), evalue_string(h.evalue), h.score, h.bias, or_dash(h.desc))
    end
end

"""
    write_dfam_table(io, result)

Write the hits of a DNA search as a table, in the format of `nhmmer --dfamtblout`.
"""
function write_dfam_table(io::IO, r::DNASearchResult)
    name = r.query.name
    qw, tw, aw = max(20, ncodeunits(name)), max(20, r.name_width), max(20, r.acc_width)
    posw = max(7, r.position_width)
    columns = ("ali-st", "ali-en", "env-st", "env-en", r.scan ? "modlen" : "sq-len")
    print(io, "# hit scores\n# ----------\n#\n")
    print(io, "# ", padright("target name", tw - 1), ' ', padright("acc", aw), ' ', padright("query name", qw),
        "   bits   e-value  bias  hmm-st  hmm-en strand", (" " * lpad(c, posw) for c in columns)..., "   description of target\n")
    print(io, "# ", padright("-"^19, tw - 1), ' ', padright("-"^19, aw), ' ', padright("-"^19, qw),
        " ------ --------- ----- ------- ------- ------", (" " * lpad("-"^7, posw) for _ in columns)..., "   ---------------------\n")
    for h in r
        d = h.domains[1]
        a = d.alignment
        @printf(io, "%s  %s %s %6.1f %s %5.1f %7d %7d %s %s %s %s %s %s   %s\n",
            padright(h.name, tw), padright(or_dash(r.scan ? h.acc : r.query.acc), aw), padright(name, qw), h.score, evalue_string(h.evalue), h.bias,
            a.hmm_from, a.hmm_to, strand_field(h), (lpad(x, posw) for x in (a.seq_from, a.seq_to, d.env_from, d.env_to, target_length(r, a)))..., or_dash(h.desc))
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
    r.scan && throw(ArgumentError("the models are needed to score their alignments"))
    isempty(r) && return
    p = SearchProfile(r.query, Background(r.query.abc))
    foreach(h -> write_alignment_scores(io, r, h, p), r)
end
function write_alignment_scores(io::IO, r::DNASearchResult, h::Hit, p::SearchProfile)
    a = h.domains[1].alignment
    print(io, r.query.name, ' ', h.name, ' ', a.seq_from, ' ', a.seq_to, " :")
    for sc in alignment_scores(p, a)
        sc == -Inf ? print(io, " >") : @printf(io, " %.3f", sc)
    end
    println(io)
end

MSA(r::DNASearchResult; program="nhmmer") = align_hits(r, program; all_consensus=false)
