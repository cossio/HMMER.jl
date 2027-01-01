# The HMMER programs: functions that read files and write files. An input can also be a stream,
# and `-` is the standard input.

"""
Call `f` with `n` streams open for writing to temporary files; returns the paths. If `f`
fails, the files are deleted.
"""
function with_output_files(f, n::Int)
    paths = [tempname() for _ in 1:n]
    files = IOStream[]
    try
        foreach(path -> push!(files, open(path, "w")), paths)
        f(paths, files...)
    catch
        foreach(close, files)
        foreach(path -> rm(path; force=true), paths)
        rethrow()
    end
    foreach(close, files)
    return paths
end

"Two inputs can't both come from the standard input."
check_standard_input(a, b) = a == b == "-" && fail("Either input may be '-' (to read from stdin), but not both.")

check_sequence_file(input) =
    input isa IO || input == "-" || isfile(input) || fail("Failed to open sequence file ", input, " for reading")

write_settings(io::IO, width::Int, settings) = foreach(settings) do (what, value)
    isnothing(value) || print(io, padright("# $what:", width), value, '\n')
end

# --- options that the search programs share ---------------------------------------------

"Options for the text output, as [`write_results`](@ref) takes them, from those of the programs."
function text_options(; acc::Bool=false, noali::Bool=false, notextw::Bool=false, textw=nothing)
    notextw && !isnothing(textw) && throw(ArgumentError("these options are mutually exclusive: notextw, textw"))
    isnothing(textw) || textw >= TEXT_WIDTH || throw(ArgumentError("textw must be at least $TEXT_WIDTH"))
    return (; acc, noali, textw=notextw ? nothing : something(textw, TEXT_WIDTH))
end

"""
Write the options of a search to the header of its report, those that are not the defaults.
`text` and `options` are the keyword arguments of [`text_options`](@ref) and
[`SearchOptions`](@ref), and `target` is what reports call the targets.
"""
function write_search_settings(io::IO, target, text, options)
    write_text_settings(io, text)
    write_threshold_settings(io, target, options)
    write_scoring_settings(io, options)
end

write_text_settings(io::IO, text) = write_settings(io, 35, (
    "prefer accessions over names" => text.acc ? "yes" : nothing,
    "show alignments in output" => text.noali ? "no" : nothing,
    "max ASCII text line length" => isnothing(text.textw) ? "unlimited" : text.textw == TEXT_WIDTH ? nothing : text.textw,
))

"The value of an option, or `nothing` if it is the default."
function given(options, name::Symbol, default=nothing)
    x = get(values(options), name, nothing)
    return x == default ? nothing : x
end

function write_threshold_settings(io::IO, target, options; default_incE=DEFAULT_INCE, from=">=")
    function real(name, default=nothing; prefix="")
        x = given(options, name, default)
        return isnothing(x) ? nothing : prefix * general_format(x, 6)
    end
    evalue(name, default) = real(name, default; prefix="E-value <= ")
    score(name, from=">=") = real(name; prefix="score $from ")
    flag(name, text) = isnothing(given(options, name, false)) ? nothing : text
    write_settings(io, 35, (
        "$target reporting threshold" => evalue(:E, DEFAULT_E),
        "$target reporting threshold" => score(:T, from),
        "domain reporting threshold" => evalue(:domE, DEFAULT_E),
        "domain reporting threshold" => score(:domT, from),
        "$target inclusion threshold" => evalue(:incE, default_incE),
        "$target inclusion threshold" => score(:incT),
        "domain inclusion threshold" => evalue(:incdomE, default_incE),
        "domain inclusion threshold" => score(:incdomT),
        "model-specific thresholding" => flag(:cut_ga, "GA cutoffs"),
        "model-specific thresholding" => flag(:cut_nc, "NC cutoffs"),
        "model-specific thresholding" => flag(:cut_tc, "TC cutoffs"),
        "Max sensitivity mode" => flag(:max, "on [all heuristic filters off]"),
    ))
    write_settings(io, 32, (
        "MSV filter P threshold" => real(:F1, MSV_THRESHOLD; prefix="<= "),
        "Vit filter P threshold" => real(:F2, VITERBI_THRESHOLD; prefix="<= "),
        "Fwd filter P threshold" => real(:F3, FORWARD_THRESHOLD; prefix="<= "),
    ))
    write_settings(io, 35, ("biased composition HMM filter" => flag(:nobias, "off"),))
end

function write_scoring_settings(io::IO, options)
    size(name) = (x = given(options, name); isnothing(x) ? nothing : @sprintf("%.0f", x))
    seed = given(options, :seed, 42)
    write_settings(io, 35, (
        "null2 bias corrections" => isnothing(given(options, :nonull2, false)) ? nothing : "off",
        "sequence search space set to" => size(:Z),
        "domain search space set to" => size(:domZ),
        "random number seed" => seed == 0 ? "one-time arbitrary" : nothing,
        "random number seed set to" => seed, # HMMER writes both when it is zero
    ))
end

"The command that would run a program, given pairs of options and values."
function command_line(program, options, arguments...)
    words = Any[program]
    for (name, value) in options
        (isnothing(value) || value === false) && continue
        push!(words, length(String(name)) == 1 ? "-$name" : "--$name")
        value === true || push!(words, value)
    end
    return join((words..., arguments...), ' ')
end

"""
The options to build models, from keyword arguments named like the flags of the programs. Flags
that are not given are `false` or `nothing`.
"""
function build_options(;
    fast::Bool=false, hand::Bool=false, symfrac=nothing, fragthresh=nothing,
    wpb::Bool=false, wgsc::Bool=false, wblosum::Bool=false, wnone::Bool=false, wid=nothing,
    eent::Bool=false, eclust::Bool=false, enone::Bool=false, eset=nothing, ere=nothing, esigma=nothing, eid=nothing,
    pnone::Bool=false, plaplace::Bool=false, values...,
)
    exclusive(; fast, hand)
    exclusive(; wpb, wgsc, wblosum, wnone)
    exclusive(; eent, eclust, enone, eset=!isnothing(eset))
    exclusive(; pnone, plaplace)
    requires(ok, name, flag) = ok || throw(ArgumentError("`$name` requires `$flag=true`"))
    requires(!hand || isnothing(symfrac), :symfrac, :fast)
    requires(wblosum || isnothing(wid), :wid, :wblosum)
    requires(eclust || isnothing(eid), :eid, :eclust)
    given = filter(!isnothing ∘ last, pairs((; symfrac, fragthresh, wid, ere, esigma, eid, values...)))
    return BuildOptions(;
        columns=hand ? :hand : :fast,
        weights=wgsc ? :gsc : wblosum ? :blosum : wnone ? :none : :pb,
        neff=eclust ? :clusters : enone ? :none : something(eset, :entropy),
        prior=pnone ? :none : plaplace ? :laplace : :dirichlet,
        given...,
    )
end

"Check that at most one of the flags is set."
function exclusive(; flags...)
    count(values(values(flags))) <= 1 ||
        throw(ArgumentError(join(("`$name`" for name in keys(flags)), ", ", " and ") * " are mutually exclusive"))
end

"The alphabet asserted by flags, or `nothing`."
function asserted_alphabet(amino::Bool, dna::Bool, rna::Bool)
    exclusive(; amino, dna, rna)
    return amino ? AMINO : dna ? DNA : rna ? RNA : nothing
end

"The lines that `hmmbuild` prints about the options that differ from the defaults."
function build_settings(o::BuildOptions, cpu)
    d = BuildOptions()
    used(name, show=string) = (x = getfield(o, name); x == getfield(d, name) ? nothing : show(x))
    fitted(name, show=string) = (x = o.calibration[name]; x == d.calibration[name] ? nothing : show(x))
    fixed(x) = @sprintf("%f", x)
    short(x) = @sprintf("%.3f", x)
    bits(x) = @sprintf("%f bits", x)
    return (
        "model architecture construction" => o.columns === :hand ? "hand-specified by RF annotation" : nothing,
        "sym fraction for model structure" => used(:symfrac, short),
        "seq called frag if L <= x*alen" => used(:fragthresh, short),
        "relative weighting scheme" => used(:weights, x -> (gsc="G/S/C", blosum="BLOSUM filter", none="none")[x]),
        "frac id cutoff for BLOSUM wgts" => used(:wid, fixed),
        "effective seq number scheme" => o.neff === :clusters ? "single linkage clusters" : o.neff === :none ? "none" : nothing,
        "effective seq number" => o.neff isa Float64 ? "set to " * fixed(o.neff) : nothing,
        "minimum rel entropy target" => used(:ere, bits),
        "entropy target sigma parameter" => used(:esigma, bits),
        "frac id cutoff for --eclust" => used(:eid, fixed),
        "prior scheme" => used(:prior, x -> (none="none", laplace="Laplace +1")[x]),
        "seq length for MSV Gumbel mu fit" => fitted(:EmL),
        "seq number for MSV Gumbel mu fit" => fitted(:EmN),
        "seq length for Vit Gumbel mu fit" => fitted(:EvL),
        "seq number for Vit Gumbel mu fit" => fitted(:EvN),
        "seq length for Fwd exp tau fit" => fitted(:EfL),
        "seq number for Fwd exp tau fit" => fitted(:EfN),
        "tail mass for Fwd exp tau fit" => fitted(:Eft, fixed),
        "gap open probability" => used(:popen, fixed),
        "gap extend probability" => used(:pextend, fixed),
        "max insert length" => used(:maxinsertlen),
        "number of worker threads" => cpu,
        (o.calibration.seed == 0 ? "random number seed" : "random number seed set to") =>
            fitted(:seed, x -> x == 0 ? "one-time arbitrary" : string(x)),
        "window length tail mass" => used(:w_beta, x -> general_format(x, 6) * " bits"),
        "window length " => used(:w_length),
    )
end

"""
    hmmbuild(msafile; options...)

Build a profile HMM from each multiple sequence alignment in `msafile`.

Returns a named tuple with the paths of the output files:
- `hmmout`: the profile HMMs
- `o`: summary of the models built
- `O`: the alignments, annotated with the columns that became part of the model

Keyword arguments mirror the command-line options of the `hmmbuild` program. Options without an
argument are `true` or `false`.
- `n`: name of the model, if there is only one alignment. By default the name of the
  alignment or, if it has none, of the file.
- `amino`, `dna`, `rna`: assert the alphabet of the alignment, instead of guessing it
- `informat`: format of `msafile`, as for [`MSAReader`](@ref); by default it is detected
- `cpu`: number of threads to use; by default, all the threads of the Julia session

How columns of the alignment become match states:
- `fast`: those with a fraction of residues, as opposed to gaps, of at least `symfrac=0.5`
  (the default)
- `hand`: those marked in the reference annotation of the alignment
- `fragthresh=0.5`: take sequences of length up to this fraction of that of the alignment as
  fragments

Relative weights of the sequences:
- `wpb`: position-based (the default)
- `wgsc`: from a tree, by the Gerstein/Sonnhammer/Chothia algorithm
- `wblosum`: from clusters, with identity `wid=0.62`
- `wnone`: uniform

Effective number of sequences:
- `eent`: to get a relative entropy of at least `ere` bits per position, by default 0.59 for
  proteins and 0.62 for nucleic acids, and of about `esigma=45.0` bits in total (the default)
- `eclust`: the number of clusters, with identity `eid=0.62`
- `enone`: the number of sequences
- `eset`: this number

Estimation of the parameters:
- `pnone`: use no prior; probabilities are observed frequencies
- `plaplace`: use a Laplace +1 prior, instead of a mixture Dirichlet prior
- `popen`, `pextend`: fix the probabilities of opening and extending a gap
- `maxinsertlen`: limit to the expected length of insertions

Calibration of E-values, and others:
- `EmL=200`, `EmN=200`, `EvL=200`, `EvN=200`, `EfL=100`, `EfN=200`: length and number of random
  sequences for the MSV, Viterbi and Forward scores
- `Eft=0.04`: mass of the tail fitted for Forward scores
- `seed=42`: seed for the random sequences; 0 picks an arbitrary one
- `w_length`, `w_beta=1e-7`: for nucleic acids, upper bound on the length of a hit, and the
  probability of a longer one from which it is computed by default

To build models from alignments in memory, see [`build`](@ref).
"""
function hmmbuild(msafile; n=nothing, amino::Bool=false, dna::Bool=false, rna::Bool=false, informat=nothing, cpu=nothing, flags...)
    started = time()
    options = build_options(; flags...)
    abc = something(asserted_alphabet(amino, dna, rna), :guess)
    msas = MSAReader(msafile; format=informat, abc)
    threads = max(1, something(cpu, Threads.nthreads()))
    paths = with_output_files(3) do (hmmout, o, O), hmmfile, io, processed
        write_banner(io, "hmmbuild", "profile HMM construction from multiple sequence alignments")
        write_settings(io, 36, (
            "input alignment file" => input_name(msafile),
            "output HMM file" => hmmout,
            "name (the single) HMM" => n,
            "output directed to file" => o,
            "processed alignment resaved to" => O,
            "input alignment is asserted as" => amino ? "protein" : dna ? "DNA" : rna ? "RNA" : nothing,
            build_settings(options, cpu)...,
        ))
        print(io, RULE, "\n\n")
        write_build_header(io, msas.abc)
        count = 0
        bg = Background(msas.abc)
        for batch in Iterators.partition(msas, 4 * threads)
            names = [build_name(msa, n, msafile, count + i, length(batch)) for (i, msa) in enumerate(batch)]
            built = Vector{BuildResult}(undef, length(batch))
            parallel_foreach(() -> nothing, length(batch), threads) do _, i
                built[i] = build_with_traces(batch[i], names[i], options)
            end
            for (msa, b) in zip(batch, built)
                count += 1
                write_build_row(io, count, msa, b, bg)
                write_hmm(hmmfile, b.hmm)
                write_msa(processed, processed_alignment(b), "stockholm")
            end
        end
        count == 0 && fail("Alignment input appears empty?")
        elapsed = time() - started
        @printf(io, "\n# CPU time: %.2fu 0.00s %s Elapsed: %s\n", elapsed, time_string(elapsed), time_string(elapsed))
    end
    hmmout, o, O = paths
    return (; hmmout, o, O)
end

"Name for the model of alignment `idx` of a file, read in a batch of `nbatch`."
function build_name(msa::MSA, n, msafile, idx::Int, nbatch::Int)
    if idx > 1 || nbatch > 1
        isnothing(n) || fail("Oops. Wait. You can't use -n with an alignment database.")
        isnothing(msa.name) && fail("Oops. Wait. I need name annotation on each alignment in a multi MSA file; failed on #", idx)
    end
    isnothing(n) || return String(n)
    isnothing(msa.name) || return msa.name
    (msafile isa IO || msafile == "-") &&
        fail("Failed to set model name: msa has no name, no msa filename, and no -n")
    return first(splitext(basename(msafile)))
end

function write_build_header(io::IO, abc::Alphabet)
    w1, w2 = isnucleic(abc) ? ("     W", " -----") : ("", "")
    print(io, "# idx name                  nseq  alen  mlen", w1, " eff_nseq re/pos description\n",
        "#---- -------------------- ----- ----- -----", w2, " -------- ------ -----------\n")
end

function write_build_row(io::IO, idx::Int, msa::MSA, b::BuildResult, bg::Background)
    hmm = b.hmm
    @printf(io, "%-5d %s %5d %5d %5d ", idx, padright(b.msa.name, 20), nseq(msa), msa.alen, hmm.M)
    isnucleic(hmm.abc) && @printf(io, "%5d ", hmm.max_length)
    @printf(io, "%8.2f %6.3f %s\n", hmm.eff_nseq, mean_match_relative_entropy(hmm, bg), something(msa.desc, ""))
end

"""
    hmmsearch(hmmfile, seqdb; cpu=nothing, tformat=nothing, acc=false, noali=false, notextw=false, textw=nothing, options...)

Search the sequence database `seqdb` with the profile HMMs in `hmmfile`.

One of them can be `"-"`, the standard input. But `seqdb` can't if there are several profiles.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with alignments
- `A`: multiple alignment of all significant hits
- `tblout`: table of sequences with hits
- `domtblout`: table of domains
- `pfamtblout`: tables of sequences and domains, in the format of Pfam

Keyword arguments mirror the command-line options of the `hmmsearch` program:
- `cpu`: number of threads to use; by default, all the threads of the Julia session
- `tformat`: format of `seqdb`; by default it is detected
- `acc`: if `true`, show accessions instead of names in the main report, where available
- `noali`: if `true`, leave out the alignments of the main report
- `textw`: maximum width of the lines of the main report; 120 by default, which is the minimum
- `notextw`: if `true`, do not limit the width of lines
- `E`, `T`, `domE`, `domT`, `incE`, `incT`, `incdomE`, `incdomT`, `cut_ga`, `cut_nc`, `cut_tc`,
  `Z`, `domZ`, `nonull2`, `seed`, `F1`, `F2`, `F3`, `nobias`, `max`: see [`search`](@ref)

To get the hits as Julia objects, see [`search`](@ref).
"""
function hmmsearch(hmmfile, seqdb; cpu=nothing, tformat=nothing, acc::Bool=false, noali::Bool=false, notextw::Bool=false, textw=nothing, options...)
    text = text_options(; acc, noali, notextw, textw)
    search_options = SearchOptions(; options...)
    check_standard_input(hmmfile, seqdb)
    hmms = HMMReader(hmmfile)
    if seqdb == "-"
        hmms = collect(hmms)
        length(hmms) > 1 && fail("Target sequence file - isn't rewindable; can't search it with multiple queries")
    end
    check_sequence_file(seqdb)
    database = SequenceFile(seqdb, tformat)
    paths = with_output_files(5) do files, io, alignment, tblout, domtblout, pfamtblout
        write_banner(io, "hmmsearch", "search profile(s) against a sequence database")
        write_settings(io, 35, (
            "query HMM file" => input_name(hmmfile),
            "target sequence database" => input_name(seqdb),
            "output directed to file" => files[1],
            "MSA of all hits saved to file" => files[2],
            "per-seq hits tabular output" => files[3],
            "per-dom hits tabular output" => files[4],
            "pfam-style tabular hit output" => files[5],
        ))
        write_search_settings(io, "sequence", text, options)
        write_settings(io, 35, ("targ <seqfile> format asserted" => tformat, "number of worker threads" => cpu))
        print(io, RULE, "\n\n")
        header = true
        threads = something(cpu, Threads.nthreads())
        search(hmms, database, search_options, threads) do result
            write_results(io, result; text...)
            write_hits_alignment(io, alignment, MSA(result), text, files[2])
            write_target_table(tblout, result; header)
            write_domain_table(domtblout, result; header)
            write_pfam_table(pfamtblout, result)
            header = false
        end
        println(io, "[ok]")
        outputs = (:o, :A, :tblout, :domtblout, :pfamtblout) .=> files
        command = command_line("hmmsearch", (outputs..., pairs((; acc, noali, notextw, textw))..., options..., :tformat => tformat, :cpu => cpu), input_name(hmmfile), input_name(seqdb))
        foreach(table -> write_table_tail(table, "hmmsearch", "SEARCH", input_name(hmmfile), input_name(seqdb), command), (tblout, domtblout, pfamtblout))
    end
    o, A, tblout, domtblout, pfamtblout = paths
    return (; o, A, tblout, domtblout, pfamtblout)
end

"Save the alignment of the hits of a search, if there are any, and say so in the report."
function write_hits_alignment(io::IO, alignment::IO, msa::Union{MSA,Nothing}, text, path)
    isnothing(msa) && return println(io, "# No hits satisfy inclusion thresholds; no alignment saved")
    write_msa(alignment, msa, isnothing(text.textw) ? "pfam" : "stockholm")
    println(io, "# Alignment of ", nseq(msa), " hits satisfying inclusion thresholds saved to: ", path)
end

"""
    hmmpress(hmmfile; f=false)

Prepare the profile HMMs in `hmmfile` for [`hmmscan`](@ref).

Makes four files next to `hmmfile`, and returns a named tuple with their paths and that of the
report `o`:
- `h3m`: the profile HMMs, in binary format
- `h3i`: an index of them
- `h3f`, `h3p`: profiles for the first filter of the search, and for the rest of it

The names of the models must be different. Keyword arguments mirror the command-line options of
the `hmmpress` program:
- `f`: if `true`, replace the files if they exist; otherwise that is an error
"""
function hmmpress(hmmfile; f::Bool=false)
    hmmfile == "-" && fail("Can't use - for <hmmfile> argument: can't index standard input")
    hmms = HMMReader(hmmfile)
    open(io -> read(io, 2), hmmfile) == [0x1f, 0x8b] && fail("HMM file ", hmmfile, " must be a normal file, not gzipped or a stdin pipe")
    h3m, h3i, h3f, h3p = map(suffix -> hmmfile * suffix, PRESSED_SUFFIXES)
    for (what, path) in (("SSI index file", h3i), ("Binary HMM file", h3m), ("Binary MSV filter file", h3f), ("Binary profile file", h3p))
        !f && isfile(path) && fail(what, " ", path, " already exists;\nDelete old hmmpress indices first")
    end
    o, = with_output_files(1) do _, io
        models, accessions = press(hmms, hmmfile)
        print(io, "Working...    done.\nPressed and indexed ", models, " HMMs (", models, " names",
            accessions > 0 ? " and $accessions accessions" : "", ").\n",
            "Models pressed into binary file:   ", h3m, "\nSSI index for binary model file:   ", h3i,
            "\nProfiles (MSV part) pressed into:  ", h3f, "\nProfiles (remainder) pressed into: ", h3p, '\n')
    end
    return (; o, h3m, h3i, h3f, h3p)
end

"""
    hmmscan(hmmdb, seqfile; cpu=nothing, qformat=nothing, acc=false, noali=false, notextw=false, textw=nothing, options...)

Search the profile HMMs in `hmmdb`, which [`hmmpress`](@ref) must have prepared, for those that
match each of the sequences in `seqfile`, which can be `"-"` for the standard input.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with alignments
- `tblout`: table of models with hits
- `domtblout`: table of domains
- `pfamtblout`: tables of models and domains, in the format of Pfam

Keyword arguments mirror the command-line options of the `hmmscan` program. They are those of
[`hmmsearch`](@ref), and:
- `qformat`: format of `seqfile`; by default it is detected

To get the hits as Julia objects, see [`scan`](@ref).
"""
function hmmscan(hmmdb, seqfile; cpu=nothing, qformat=nothing, acc::Bool=false, noali::Bool=false, notextw::Bool=false, textw=nothing, options...)
    text = text_options(; acc, noali, notextw, textw)
    search_options = SearchOptions(; options...)
    hmmdb == "-" && fail("hmmscan cannot read <hmm database> from stdin stream, because it must have hmmpress'ed auxfiles")
    isfile(hmmdb) || fail("HMM file ", hmmdb, " not found")
    db = PressedDatabase(hmmdb)
    check_sequence_file(seqfile)
    sequences = SequenceReader(seqfile; format=qformat, db.abc)
    paths = with_output_files(4) do files, io, tblout, domtblout, pfamtblout
        write_banner(io, "hmmscan", "search sequence(s) against a profile database")
        write_settings(io, 35, (
            "query sequence file" => input_name(seqfile),
            "target HMM database" => hmmdb,
            "output directed to file" => files[1],
            "per-seq hits tabular output" => files[2],
            "per-dom hits tabular output" => files[3],
            "pfam-style tabular hit output" => files[4],
        ))
        write_search_settings(io, "profile", text, options)
        write_settings(io, 35, (
            "input seqfile format asserted" => qformat,
            "multithread parallelization" => isnothing(cpu) || cpu == 0 ? nothing : "$cpu workers", # 0 is the default of HMMER
        ))
        print(io, RULE, "\n\n")
        header = true
        scan(sequences, db, search_options, something(cpu, Threads.nthreads())) do result
            write_results(io, result; text...)
            write_target_table(tblout, result; header)
            write_domain_table(domtblout, result; header)
            write_pfam_table(pfamtblout, result)
            header = false
        end
        println(io, "[ok]")
        outputs = (:o, :tblout, :domtblout, :pfamtblout) .=> files
        command = command_line("hmmscan", (outputs..., pairs((; acc, noali, notextw, textw))..., options..., :qformat => qformat, :cpu => cpu), hmmdb, input_name(seqfile))
        # HMMER gives the wrong mode in the last one
        for (table, mode) in ((tblout, "SCAN"), (domtblout, "SCAN"), (pfamtblout, "SEARCH"))
            write_table_tail(table, "hmmscan", mode, input_name(seqfile), hmmdb, command)
        end
    end
    o, tblout, domtblout, pfamtblout = paths
    return (; o, tblout, domtblout, pfamtblout)
end

"""
    hmmfetch(hmmfile, key)

Retrieve the profile HMM with name or accession `key` from `hmmfile`.

Returns a named tuple `(; o)` with the path of a file with the model. To get it as a Julia
object, see [`fetch_hmm`](@ref).
"""
function hmmfetch(hmmfile, key)
    hmm = fetch_hmm(hmmfile, key)
    o, = with_output_files((_, io) -> write_hmm(io, hmm), 1)
    return (; o)
end

"""
    hmmalign(hmmfile, seqfile; informat=nothing, outformat=nothing)

Align the sequences in `seqfile` to the profile HMM in `hmmfile`.

Returns a named tuple `(; o)` with the path of the alignment.

Keyword arguments mirror the command-line options of the `hmmalign` program:
- `informat`: format of `seqfile`; by default it is detected
- `outformat`: format of the alignment; Stockholm by default

To get the alignment as a Julia object, see [`align`](@ref).
"""
function hmmalign(hmmfile, seqfile; informat=nothing, outformat=nothing)
    check_standard_input(hmmfile, seqfile)
    format = format_symbol(MSA_FORMATS, something(outformat, "stockholm"))
    isnothing(format) && fail(outformat, " is not a recognized output MSA file format")
    msa = align(read_hmm(hmmfile), seqfile; format=informat)
    o, = with_output_files((_, io) -> write_msa(io, msa, format), 1)
    return (; o)
end
