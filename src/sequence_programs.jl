# phmmer and jackhmmer: the programs whose queries are sequences.

"Settings of the model of a single sequence, as the programs print them."
function write_score_system_settings(io::IO, options)
    return write_settings(
        io, 35, (
            "gap open probability" => maybe(six_decimals, given(options, :popen, 0.02)),
            "gap extend probability" => maybe(six_decimals, given(options, :pextend, 0.4)),
            "subst score matrix (built-in)" => given(options, :mx, "BLOSUM62"),
            "subst score matrix (file)" => given(options, :mxfile),
        )
    )
end

"Settings of the calibration of models."
function write_calibration_settings(io::IO, options)
    defaults = BuildOptions().calibration
    used(name) = given(options, name, defaults[name])
    return write_settings(
        io, 35, (
            "seq length, MSV Gumbel mu fit" => used(:EmL),
            "seq number, MSV Gumbel mu fit" => used(:EmN),
            "seq length, Vit Gumbel mu fit" => used(:EvL),
            "seq number, Vit Gumbel mu fit" => used(:EvN),
            "seq length, Fwd exp tau fit" => used(:EfL),
            "seq number, Fwd exp tau fit" => used(:EfN),
            "tail mass for Fwd exp tau fit" => maybe(six_decimals, used(:Eft)),
        )
    )
end

"Settings of the models that `jackhmmer` builds from alignments."
function write_model_settings(io::IO, o::BuildOptions)
    shown = (
        "relative weighting scheme", "frac id cutoff for BLOSUM wgts", "effective seq number scheme", "effective seq number",
        "minimum rel entropy target", "entropy target sigma parameter", "frac id cutoff for --eclust", "prior scheme",
    )
    fragthresh = o.fragthresh == BuildOptions().fragthresh ? nothing : @sprintf("%.3f", o.fragthresh)
    write_settings(io, 35, ("define fragments if <= x*alen" => fragthresh,))
    return write_settings(io, 35, filter(in(shown) ∘ first, build_settings(o, nothing)))
end

write_input_settings(io::IO, qformat, tformat, cpu) = write_settings(
    io, 35, (
        "query <seqfile> format asserted" => qformat,
        "target <seqdb> format asserted" => tformat,
        "number of worker threads" => cpu,
    )
)

"The sequences of a file of queries, which are proteins. Like in HMMER, empty ones are skipped."
read_queries(seqfile, format) = Iterators.filter(sq -> length(sq) > 0, SequenceReader(seqfile; format, abc = AMINO))

"The options about scores, with the matrix itself instead of its file, which is then read only once."
function read_scoring(; mx = nothing, mxfile = nothing, options...)
    exclusive(; mx, mxfile)
    return (; options..., mx = isnothing(mxfile) ? mx : read_score_matrix(mxfile, AMINO))
end

"These programs do not use thresholds of models, which their queries lack."
refuse_cutoffs(options) = foreach((:cut_ga, :cut_nc, :cut_tc)) do name
    haskey(options, name) && throw(ArgumentError("there is no option `$name`"))
end

"""
    phmmer(seqfile, seqdb; cpu=nothing, acc=false, noali=false, notextw=false, textw=nothing, options...)

Search the protein sequence database `seqdb` with each protein sequence in `seqfile`.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with alignments
- `A`: multiple alignment of all significant hits
- `tblout`: table of sequences with hits
- `domtblout`: table of domains
- `pfamtblout`: tables of sequences and domains, in the format of Pfam

Keyword arguments mirror the command-line options of the `phmmer` program:
- `cpu`, `acc`, `noali`, `notextw`, `textw`, and the options of the search, such as `E`: the same
  as in [`hmmsearch`](@ref), except `cut_ga`, `cut_nc` and `cut_tc`
- `popen`, `pextend`: probabilities of opening and of extending a gap; 0.02 and 0.4 by default
- `mx`: name of the score matrix, `"BLOSUM62"` by default. The others are PAM30, PAM70, PAM120,
  PAM240, BLOSUM45, BLOSUM50, BLOSUM80 and BLOSUM90
- `mxfile`: file with another score matrix, in the format of BLAST
- `EmL`, `EmN`, `EvL`, `EvN`, `EfL`, `EfN`, `Eft`: see [`build`](@ref)
- `qformat`, `tformat`: formats of `seqfile` and `seqdb`; by default they are detected

To get the hits as Julia objects, see [`search`](@ref).
"""
function phmmer(
        seqfile, seqdb; qformat = nothing, tformat = nothing, cpu = nothing,
        acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing, options...,
    )
    text = text_options(; acc, noali, notextw, textw)
    refuse_cutoffs(options)
    forscores, others = take_options(options, SCORE_SYSTEM_OPTIONS)
    calibration, for_search = take_options(others, filter(!=(:seed), CALIBRATION_OPTIONS))
    SearchOptions(; for_search...) # throws if they are not valid
    check_standard_input(seqfile, seqdb)
    queries = read_queries(seqfile, qformat)
    database = open_database(SequenceFile(seqdb, tformat), AMINO)
    threads = thread_count(cpu)
    query, target = input_name(seqfile), input_name(seqdb)
    return with_output_files(:o, :A, :tblout, :domtblout, :pfamtblout) do files, paths
        io = files.o
        write_banner(io, "phmmer", "search a protein sequence against a protein database")
        write_settings(
            io, 35, (
                "query sequence file" => query,
                "target sequence database" => target,
                "output directed to file" => paths.o,
                "MSA of hits saved to file" => paths.A,
                "per-seq hits tabular output" => paths.tblout,
                "per-dom hits tabular output" => paths.domtblout,
                "pfam-style tabular hit output" => paths.pfamtblout,
            )
        )
        write_text_settings(io, text)
        write_score_system_settings(io, forscores)
        write_threshold_settings(io, "sequence", for_search)
        null2, sizes = take_options(for_search, (:nonull2,))
        write_scoring_settings(io, null2)
        write_calibration_settings(io, calibration)
        write_scoring_settings(io, sizes)
        write_input_settings(io, qformat, tformat, cpu)
        print(io, RULE, "\n\n")
        write_reports(f -> search(f, queries, database; threads, options...), files, paths, text)
        finish_reports(files, "phmmer", query, target, paths, (; acc, noali, notextw, textw), options, (; qformat, tformat, cpu))
    end
end

"""
    jackhmmer(seqfile, seqdb; N=5, chkhmm=nothing, chkali=nothing, options...)

Search the protein sequence database `seqdb` iteratively with each protein sequence in `seqfile`:
the significant hits of each round make the profile HMM that searches in the next one, until no
new sequences are found.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with the results of all rounds
- `A`: multiple alignment of the query and all significant hits of the last round
- `tblout`: table of sequences with hits in the last round
- `domtblout`: table of domains in the last round

Keyword arguments mirror the command-line options of the `jackhmmer` program:
- `N`: maximum number of rounds
- `chkhmm`, `chkali`: if given, save the model that is used in each round `i` to the file
  `<chkhmm>-<i>.hmm`, and the alignment of its significant hits to `<chkali>-<i>.sto`
- those of [`phmmer`](@ref). `popen`, `pextend`, `mx` and `mxfile` are for the first round, and
  the defaults of `incE` and `incdomE` are 0.001
- to build the models of the next rounds, as in [`hmmbuild`](@ref): `fragthresh`, `wpb`, `wgsc`,
  `wblosum`, `wnone`, `wid`, `eent`, `eclust`, `enone`, `eset`, `ere`, `esigma`, `eid`, `pnone`
  and `plaplace`

To get the results as Julia objects, see [`search_iteratively`](@ref).
"""
function jackhmmer(
        seqfile, seqdb; N::Integer = 5, chkhmm = nothing, chkali = nothing, qformat = nothing, tformat = nothing, cpu = nothing,
        acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing, options...,
    )
    text = text_options(; acc, noali, notextw, textw)
    refuse_cutoffs(options)
    forscores, others = take_options(options, SCORE_SYSTEM_OPTIONS)
    calibration, others = take_options(others, filter(!=(:seed), CALIBRATION_OPTIONS))
    formodel, for_search = take_options(others, MODEL_FLAGS)
    inclusion, others = take_options(for_search, (:incE, :incT, :incdomE, :incdomT))
    (; seed) = SearchOptions(; round_inclusion(; inclusion...)..., others...) # throws if they are not valid
    keywords = build_keywords(; formodel...)
    model_options = BuildOptions(; keywords..., calibration..., seed)
    check_option(N > 0, :N, "positive")
    input_name(seqdb) == "-" && fail("jackhmmer cannot read <seqdb> from stdin stream") # as it is read many times
    scoring = read_scoring(; forscores...)
    queries = read_queries(seqfile, qformat)
    database = open_database(SequenceFile(seqdb, tformat), AMINO)
    threads = thread_count(cpu)
    checkpoints = Set{String}()
    "Write to the checkpoint file of a round, which has the results of all queries."
    function checkpoint(write, prefix, iteration, suffix)
        isnothing(prefix) && return
        path = string(prefix, '-', iteration, suffix)
        open(write, path, path in checkpoints ? "a" : "w")
        return push!(checkpoints, path)
    end
    query, target = input_name(seqfile), input_name(seqdb)
    return with_output_files(:o, :A, :tblout, :domtblout) do files, paths
        io = files.o
        write_banner(io, "jackhmmer", "iteratively search a protein sequence against a protein database")
        write_settings(
            io, 35, (
                "query sequence file" => query,
                "target sequence database" => target,
                "maximum iterations set to" => N == 5 ? nothing : N,
                "output directed to file" => paths.o,
                "MSA of hits saved to file" => paths.A,
                "per-seq hits tabular output" => paths.tblout,
                "per-dom hits tabular output" => paths.domtblout,
                "HMM checkpoint files output" => maybe(x -> "$x-<i>.hmm", chkhmm),
                "MSA checkpoint files output" => maybe(x -> "$x-<i>.sto", chkali),
            )
        )
        write_text_settings(io, text)
        write_score_system_settings(io, forscores)
        write_threshold_settings(io, "sequence", for_search; default_incE = DEFAULT_ROUND_INCE, from = "<=") # sic
        write_model_settings(io, model_options)
        write_calibration_settings(io, calibration)
        write_scoring_settings(io, for_search)
        write_input_settings(io, qformat, tformat, cpu)
        print(io, RULE, "\n\n")
        header = true
        for sequence in queries
            last = nothing
            search_iteratively(sequence, database; N, threads, keywords..., scoring..., calibration..., for_search...) do round
                (; result, msa, iteration) = round
                isnothing(last) ? (write_query(io, result.query); println(io)) : write_round_header(io, round, last)
                checkpoint(file -> write_hmm(file, round.hmm), chkhmm, iteration, ".hmm")
                checkpoint(file -> write_msa(file, msa, "pfam"), chkali, iteration, ".sto")
                write_hits(io, result; text...)
                write_round_summary(io, round, isnothing(last) ? 1 : nseq(last.msa), N)
                last = round
            end
            write_target_table(files.tblout, last.result; header)
            write_domain_table(files.domtblout, last.result; header)
            header = false
            write_hits_alignment(io, files.A, last.msa, text, paths.A)
            println(io, "//")
        end
        finish_reports(
            files, "jackhmmer", query, target, (; N = N == 5 ? nothing : N), paths,
            (; chkhmm, chkali, acc, noali, notextw, textw), options, (; qformat, tformat, cpu)
        )
    end
end

# options of `hmmbuild` that `jackhmmer` has too
const MODEL_FLAGS = (:fragthresh, :wpb, :wgsc, :wblosum, :wnone, :wid, :eent, :eclust, :enone, :eset, :ere, :esigma, :eid, :pnone, :plaplace)

"Introduce the results of a round that used the model of the previous one."
function write_round_header(io::IO, round::SearchRound, previous::SearchRound)
    n = nseq(previous.msa)
    return print(
        io, "@@\n@@ Round:                  ", round.iteration,
        "\n@@ Included in MSA:        ", n, " subsequences (query + ", n - 1, " subseqs from ", previous.targets, " targets)",
        "\n@@ Model size:             ", round.hmm.M, " positions\n@@\n\n"
    )
end

"`nprevious` is the number of sequences in the alignment of the previous round."
function write_round_summary(io::IO, round::SearchRound, nprevious::Int, N::Integer)
    print(
        io, "\n@@ New targets included:   ", round.new_targets,
        "\n@@ New alignment includes: ", nseq(round.msa), " subseqs (was ", nprevious, "), including original query\n"
    )
    return if round.converged
        print(io, "@@\n@@ CONVERGED (in ", round.iteration, " rounds). \n@@\n\n")
    elseif round.iteration < N
        print(io, "@@ Continuing to next round.\n\n")
    end
end
