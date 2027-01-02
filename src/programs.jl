# The HMMER programs: functions that read files and write files. An input can also be a stream,
# and `-` is the standard input.

"""
Call `f(files, paths)` with temporary files open for writing, and return their paths. All of these are
named tuples with the given `names`. If `f` fails, the files are deleted.
"""
function with_output_files(f, names::Symbol...)
    paths = NamedTuple{names}(map(_ -> tempname(), names))
    files = IOStream[]
    try
        foreach(path -> push!(files, open(path, "w")), paths)
        f(NamedTuple{names}(files), paths)
    catch
        foreach(close, files)
        foreach(path -> rm(path; force = true), paths)
        rethrow()
    end
    foreach(close, files)
    return paths
end

"Number of threads to use, given the option `cpu` of a program."
thread_count(cpu) = max(1, something(cpu, Threads.nthreads()))

"Two inputs can't both come from the standard input."
check_standard_input(a, b) = a == b == "-" && fail("Either input may be '-' (to read from stdin), but not both.")

check_sequence_file(input) =
    input isa IO || input == "-" || isfile(input) || fail("Failed to open sequence file ", input, " for reading")

write_settings(io::IO, width::Int, settings) = foreach(settings) do (what, value)
    isnothing(value) || print(io, padright("# $what:", width), value, '\n')
end

# --- options that the search programs share ---------------------------------------------

"Options for the text output, as [`write_results`](@ref) takes them, from those of the programs."
function text_options(; acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing)
    exclusive(; notextw, textw)
    check_option(isnothing(textw) || textw >= TEXT_WIDTH, :textw, "at least $TEXT_WIDTH")
    return (; acc, noali, textw = notextw ? nothing : something(textw, TEXT_WIDTH))
end

"""
Write the options of a search to the header of its report, those that are not the defaults.
`text` and `options` are the keyword arguments of [`text_options`](@ref) and
[`SearchOptions`](@ref), and `target` is what reports call the targets.
"""
function write_search_settings(io::IO, target, text, options)
    write_text_settings(io, text)
    write_threshold_settings(io, target, options)
    return write_scoring_settings(io, options)
end

write_text_settings(io::IO, text) = write_settings(
    io, 35, (
        "prefer accessions over names" => text.acc ? "yes" : nothing,
        "show alignments in output" => text.noali ? "no" : nothing,
        "max ASCII text line length" => isnothing(text.textw) ? "unlimited" : text.textw == TEXT_WIDTH ? nothing : text.textw,
    )
)

"The value of an option, or `nothing` if it is the default."
function given(options, name::Symbol, default = nothing)
    x = get(values(options), name, nothing)
    return x == default ? nothing : x
end

"The `text` for an option without argument, or `nothing` if it is not set."
flag(options, name::Symbol, text = "on") = get(values(options), name, false) === true ? text : nothing

function write_threshold_settings(
        io::IO, target, options; default_incE = DEFAULT_INCE, from = ">=",
        first_filter = "MSV", thresholds = (MSV_THRESHOLD, VITERBI_THRESHOLD, FORWARD_THRESHOLD),
    )
    real(name, default = nothing; prefix = "") = maybe(x -> prefix * general_format(x, 6), given(options, name, default))
    evalue(name, default) = real(name, default; prefix = "E-value <= ")
    score(name, from = ">=") = real(name; prefix = "score $from ")
    write_settings(
        io, 35, (
            "$target reporting threshold" => evalue(:E, DEFAULT_E),
            "$target reporting threshold" => score(:T, from),
            "domain reporting threshold" => evalue(:domE, DEFAULT_E),
            "domain reporting threshold" => score(:domT, from),
            "$target inclusion threshold" => evalue(:incE, default_incE),
            "$target inclusion threshold" => score(:incT),
            "domain inclusion threshold" => evalue(:incdomE, default_incE),
            "domain inclusion threshold" => score(:incdomT),
            "model-specific thresholding" => flag(options, :cut_ga, "GA cutoffs"),
            "model-specific thresholding" => flag(options, :cut_nc, "NC cutoffs"),
            "model-specific thresholding" => flag(options, :cut_tc, "TC cutoffs"),
            "Max sensitivity mode" => flag(options, :max, "on [all heuristic filters off]"),
        )
    )
    write_settings(
        io, 32, (
            "$first_filter filter P threshold" => real(:F1, thresholds[1]; prefix = "<= "),
            "Vit filter P threshold" => real(:F2, thresholds[2]; prefix = "<= "),
            "Fwd filter P threshold" => real(:F3, thresholds[3]; prefix = "<= "),
        )
    )
    return write_settings(io, 35, ("biased composition HMM filter" => flag(options, :nobias, "off"),))
end

function write_scoring_settings(io::IO, options)
    size(name) = maybe(x -> @sprintf("%.0f", x), given(options, name))
    write_settings(
        io, 35, (
            "null2 bias corrections" => flag(options, :nonull2, "off"),
            "sequence search space set to" => size(:Z),
            "domain search space set to" => size(:domZ),
        )
    )
    return write_seed_setting(io, options)
end

function write_seed_setting(io::IO, options)
    seed = given(options, :seed, 42)
    return write_settings(
        io, 35, (
            "random number seed" => seed == 0 ? "one-time arbitrary" : nothing,
            "random number seed set to" => seed, # HMMER writes both when it is zero
        )
    )
end

"The command that would run a program, given collections of options with their values."
function command_line(program, options, arguments...)
    words = Any[program]
    for group in options, (name, value) in pairs(group)
        (isnothing(value) || value === false) && continue
        push!(words, length(String(name)) == 1 ? "-$name" : "--$name")
        value === true || push!(words, value)
    end
    return join((words..., arguments...), ' ')
end

"""
Write each result that `search(f)` passes to `f` in the report and the tables of a program, which are
named like its options. `text` is from [`text_options`](@ref).
"""
function write_reports(search, files, paths, text)
    header = true
    return search() do result
        write_results(files.o, result; text...)
        haskey(files, :A) && write_hits_alignment(files.o, files.A, MSA(result), text, paths.A)
        write_target_table(files.tblout, result; header)
        haskey(files, :domtblout) && write_domain_table(files.domtblout, result; header)
        haskey(files, :pfamtblout) && write_pfam_table(files.pfamtblout, result)
        haskey(files, :dfamtblout) && write_dfam_table(files.dfamtblout, result)
        header = false
    end
end

"Save the alignment of the hits of a search, if there are any, and say so in the report."
function write_hits_alignment(io::IO, alignment::IO, msa::Union{MSA, Nothing}, text, path)
    isnothing(msa) && return println(io, "# No hits satisfy inclusion thresholds; no alignment saved")
    write_msa(alignment, msa, isnothing(text.textw) ? "pfam" : "stockholm")
    return println(io, "# Alignment of ", nseq(msa), " hits satisfying inclusion thresholds saved to: ", path)
end

"Write the end of the report and the tables. `options` are collections of them, as for [`command_line`](@ref)."
function finish_reports(files, program, query, target, options...)
    println(files.o, "[ok]")
    scan = endswith(program, "scan")
    command = command_line(program, options, (scan ? (target, query) : (query, target))...)
    for name in filter(in((:tblout, :domtblout, :pfamtblout)), keys(files))
        # HMMER gives the wrong mode in the last one
        mode = scan && name !== :pfamtblout ? "SCAN" : "SEARCH"
        write_table_tail(files[name], program, mode, query, target, command)
    end
    return
end

"""
The options to build models, from keyword arguments named like the flags of the programs. Flags
that are not given are `false` or `nothing`.
"""
function build_options(;
        fast::Bool = false, hand::Bool = false, symfrac = nothing, fragthresh = nothing,
        wpb::Bool = false, wgsc::Bool = false, wblosum::Bool = false, wnone::Bool = false, wid = nothing,
        eent::Bool = false, eclust::Bool = false, enone::Bool = false, eset = nothing, ere = nothing, esigma = nothing, eid = nothing,
        pnone::Bool = false, plaplace::Bool = false, values...,
    )
    exclusive(; fast, hand)
    exclusive(; wpb, wgsc, wblosum, wnone)
    exclusive(; eent, eclust, enone, eset)
    exclusive(; pnone, plaplace)
    requires(!hand || isnothing(symfrac), "`symfrac`", :fast)
    requires(wblosum || isnothing(wid), "`wid`", :wblosum)
    requires(eclust || isnothing(eid), "`eid`", :eclust)
    given = filter(!isnothing ∘ last, pairs((; symfrac, fragthresh, wid, ere, esigma, eid, values...)))
    return BuildOptions(;
        columns = hand ? :hand : :fast,
        weights = wgsc ? :gsc : wblosum ? :blosum : wnone ? :none : :pb,
        neff = eclust ? :clusters : enone ? :none : something(eset, :entropy),
        prior = pnone ? :none : plaplace ? :laplace : :dirichlet,
        given...,
    )
end

"The alphabet asserted by flags, or `nothing`."
function asserted_alphabet(amino::Bool, dna::Bool, rna::Bool)
    exclusive(; amino, dna, rna)
    return amino ? AMINO : dna ? DNA : rna ? RNA : nothing
end

"What reports call an alphabet that was asserted, if it was."
asserted_name(abc) = abc === AMINO ? "protein" : abc === DNA ? "DNA" : abc === RNA ? "RNA" : nothing

"The lines that `hmmbuild` prints about the options that differ from the defaults."
function build_settings(o::BuildOptions, cpu; singlemx::Bool = false, mx = nothing, mxfile = nothing)
    d = BuildOptions()
    used(name, show = string) = (x = getfield(o, name); x == getfield(d, name) ? nothing : show(x))
    fitted(name, show = string) = (x = o.calibration[name]; x == d.calibration[name] ? nothing : show(x))
    short(x) = @sprintf("%.3f", x)
    bits(x) = @sprintf("%f bits", x)
    return (
        "model architecture construction" => o.columns === :hand ? "hand-specified by RF annotation" : nothing,
        "sym fraction for model structure" => used(:symfrac, short),
        "seq called frag if L <= x*alen" => used(:fragthresh, short),
        "relative weighting scheme" => used(:weights, x -> (gsc = "G/S/C", blosum = "BLOSUM filter", none = "none")[x]),
        "frac id cutoff for BLOSUM wgts" => used(:wid, six_decimals),
        "effective seq number scheme" => o.neff === :clusters ? "single linkage clusters" : o.neff === :none ? "none" : nothing,
        "effective seq number" => o.neff isa Float64 ? "set to " * six_decimals(o.neff) : nothing,
        "minimum rel entropy target" => used(:ere, bits),
        "entropy target sigma parameter" => used(:esigma, bits),
        "frac id cutoff for --eclust" => used(:eid, six_decimals),
        "prior scheme" => used(:prior, x -> (none = "none", laplace = "Laplace +1")[x]),
        "seq length for MSV Gumbel mu fit" => fitted(:EmL),
        "seq number for MSV Gumbel mu fit" => fitted(:EmN),
        "seq length for Vit Gumbel mu fit" => fitted(:EvL),
        "seq number for Vit Gumbel mu fit" => fitted(:EvN),
        "seq length for Fwd exp tau fit" => fitted(:EfL),
        "seq number for Fwd exp tau fit" => fitted(:EfN),
        "tail mass for Fwd exp tau fit" => fitted(:Eft, six_decimals),
        "use score matrix for 1-seq MSAs" => singlemx ? "on" : nothing,
        "gap open probability" => used(:popen, six_decimals),
        "gap extend probability" => used(:pextend, six_decimals),
        "subst score matrix (built-in)" => mx,
        "subst score matrix (file)" => mxfile,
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

Alignments of a single sequence:
- `singlemx`: make their models from a score matrix, as `phmmer` does, and not as those of
  other alignments. Then the model has the name of the sequence, and `popen` and `pextend` are, by
  default, 0.02 and 0.4 or, for nucleic acids, 0.03125 and 0.75; for all alignments, as in the
  original program.
- `mx`, `mxfile`: name of a built-in score matrix, or path of a file with another, as for
  [`build`](@ref)

Calibration of E-values, and others:
- `EmL=200`, `EmN=200`, `EvL=200`, `EvN=200`, `EfL=100`, `EfN=200`: length and number of random
  sequences for the MSV, Viterbi and Forward scores
- `Eft=0.04`: mass of the tail fitted for Forward scores
- `seed=42`: seed for the random sequences; 0 picks an arbitrary one
- `w_length`, `w_beta=1e-7`: for nucleic acids, upper bound on the length of a hit, and the
  probability of a longer one from which it is computed by default

To build models from alignments in memory, see [`build`](@ref).
"""
function hmmbuild(
        msafile; n = nothing, amino::Bool = false, dna::Bool = false, rna::Bool = false, informat = nothing, cpu = nothing,
        singlemx::Bool = false, mx = nothing, mxfile = nothing, flags...
    )
    started = time()
    options = build_options(; flags...)
    exclusive(; mx, mxfile)
    abc = something(asserted_alphabet(amino, dna, rna), :guess)
    msas = MSAReader(msafile; format = informat, abc)
    threads = thread_count(cpu)
    return with_output_files(:hmmout, :o, :O) do files, paths
        io = files.o
        write_banner(io, "hmmbuild", "profile HMM construction from multiple sequence alignments")
        write_settings(
            io, 36, (
                "input alignment file" => input_name(msafile),
                "output HMM file" => paths.hmmout,
                "name (the single) HMM" => n,
                "output directed to file" => paths.o,
                "processed alignment resaved to" => paths.O,
                "input alignment is asserted as" => asserted_name(abc),
                build_settings(options, cpu; singlemx, mx, mxfile)...,
            )
        )
        print(io, RULE, "\n\n")
        write_build_header(io, msas.abc)
        count = 0
        bg = Background(msas.abc)
        system, model_options = if singlemx
            popen = something(options.popen, isnucleic(msas.abc) ? 0.03125 : 0.02)
            pextend = something(options.pextend, isnucleic(msas.abc) ? 0.75 : 0.4)
            ScoreSystem(msas.abc; popen, pextend, mx, mxfile), build_options(; flags..., popen, pextend)
        else
            nothing, options
        end
        for batch in Iterators.partition(msas, 4 * threads)
            names = [build_name(msa, n, msafile, count + i, length(batch)) for (i, msa) in enumerate(batch)]
            built = parallel_map(collect(zip(batch, names)), threads) do (msa, name)
                singlemx && nseq(msa) == 1 ? build_single(msa, name, system, model_options) : build_with_traces(msa, name, model_options)
            end
            for (msa, b) in zip(batch, built)
                count += 1
                write_build_row(io, count, msa, b, bg)
                write_hmm(files.hmmout, b.hmm)
                isempty(b.traces) || write_msa(files.O, processed_alignment(b), "stockholm")
            end
        end
        count == 0 && fail("Alignment input appears empty?")
        println(io)
        write_times(io, time() - started)
    end
end

"The model of an alignment that has only one sequence, from a score matrix."
function build_single(msa::MSA, name, system::ScoreSystem, options::BuildOptions)
    hmm = sequence_model(Sequence(msa, 1), system)
    hmm.eff_nseq = 1
    calibrate!(hmm, Background(hmm.abc); options.calibration...)
    set_max_length!(hmm, options)
    msa = copy_for_editing(msa)
    msa.name = name
    return BuildResult(hmm, msa, Trace[])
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
    return print(
        io, "# idx name                  nseq  alen  mlen", w1, " eff_nseq re/pos description\n",
        "#---- -------------------- ----- ----- -----", w2, " -------- ------ -----------\n"
    )
end

function write_build_row(io::IO, idx::Int, msa::MSA, b::BuildResult, bg::Background)
    hmm = b.hmm
    @printf(io, "%-5d %s %5d %5d %5d ", idx, padright(something(b.msa.name), 20), nseq(msa), msa.alen, hmm.M)
    isnucleic(hmm.abc) && @printf(io, "%5d ", hmm.max_length)
    return @printf(io, "%8.2f %6.3f %s\n", hmm.eff_nseq, mean_match_relative_entropy(hmm, bg), something(msa.desc, ""))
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
function hmmsearch(hmmfile, seqdb; cpu = nothing, tformat = nothing, acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing, options...)
    text = text_options(; acc, noali, notextw, textw)
    search_options = SearchOptions(; options...)
    check_standard_input(hmmfile, seqdb)
    reader = HMMReader(hmmfile)
    hmms = seqdb == "-" ? collect(reader) : reader
    if hmms isa Vector
        length(hmms) > 1 && fail("Target sequence file - isn't rewindable; can't search it with multiple queries")
    end
    check_sequence_file(seqdb)
    database = SequenceFile(seqdb, tformat)
    query, target = input_name(hmmfile), input_name(seqdb)
    return with_output_files(:o, :A, :tblout, :domtblout, :pfamtblout) do files, paths
        io = files.o
        write_banner(io, "hmmsearch", "search profile(s) against a sequence database")
        write_settings(
            io, 35, (
                "query HMM file" => query,
                "target sequence database" => target,
                "output directed to file" => paths.o,
                "MSA of all hits saved to file" => paths.A,
                "per-seq hits tabular output" => paths.tblout,
                "per-dom hits tabular output" => paths.domtblout,
                "pfam-style tabular hit output" => paths.pfamtblout,
            )
        )
        write_search_settings(io, "sequence", text, options)
        write_settings(io, 35, ("targ <seqfile> format asserted" => tformat, "number of worker threads" => cpu))
        print(io, RULE, "\n\n")
        write_reports(f -> search(f, hmms, database, search_options, thread_count(cpu)), files, paths, text)
        finish_reports(files, "hmmsearch", query, target, paths, (; acc, noali, notextw, textw), options, (; tformat, cpu))
    end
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
function hmmpress(hmmfile::AbstractString; f::Bool = false)
    hmmfile == "-" && fail("Can't use - for <hmmfile> argument: can't index standard input")
    hmms = HMMReader(hmmfile)
    isgzipped(hmmfile) && fail("HMM file ", hmmfile, " must be a normal file, not gzipped or a stdin pipe")
    h3m, h3i, h3f, h3p = map(suffix -> hmmfile * suffix, PRESSED_SUFFIXES)
    for (what, path) in (("SSI index file", h3i), ("Binary HMM file", h3m), ("Binary MSV filter file", h3f), ("Binary profile file", h3p))
        !f && isfile(path) && fail(what, " ", path, " already exists;\nDelete old hmmpress indices first")
    end
    (; o) = with_output_files(:o) do (; o), _
        models, accessions = press(hmms, hmmfile)
        write_index_summary(o, "Pressed and indexed", models, accessions)
        print(
            o, "Models pressed into binary file:   ", h3m, "\nSSI index for binary model file:   ", h3i,
            "\nProfiles (MSV part) pressed into:  ", h3f, "\nProfiles (remainder) pressed into: ", h3p, '\n'
        )
    end
    return (; o, h3m, h3i, h3f, h3p)
end

write_index_summary(io::IO, action, models, accessions) = println(
    io, "Working...    done.\n", action, ' ', models,
    " HMMs (", models, " names", accessions > 0 ? " and $accessions accessions" : "", ")."
)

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
function hmmscan(hmmdb, seqfile; cpu = nothing, qformat = nothing, acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing, options...)
    text = text_options(; acc, noali, notextw, textw)
    search_options = SearchOptions(; options...)
    hmmdb == "-" && fail("hmmscan cannot read <hmm database> from stdin stream, because it must have hmmpress'ed auxfiles")
    isfile(hmmdb) || fail("HMM file ", hmmdb, " not found")
    db = PressedDatabase(hmmdb)
    check_sequence_file(seqfile)
    sequences = SequenceReader(seqfile; format = qformat, db.abc)
    query = input_name(seqfile)
    return with_output_files(:o, :tblout, :domtblout, :pfamtblout) do files, paths
        io = files.o
        write_banner(io, "hmmscan", "search sequence(s) against a profile database")
        write_settings(
            io, 35, (
                "query sequence file" => query,
                "target HMM database" => hmmdb,
                "output directed to file" => paths.o,
                "per-seq hits tabular output" => paths.tblout,
                "per-dom hits tabular output" => paths.domtblout,
                "pfam-style tabular hit output" => paths.pfamtblout,
            )
        )
        write_search_settings(io, "profile", text, options)
        write_settings(
            io, 35, (
                "input seqfile format asserted" => qformat,
                "multithread parallelization" => worker_setting(cpu),
            )
        )
        print(io, RULE, "\n\n")
        write_reports(f -> scan(f, sequences, db, search_options, thread_count(cpu)), files, paths, text)
        finish_reports(files, "hmmscan", query, hmmdb, paths, (; acc, noali, notextw, textw), options, (; qformat, cpu))
    end
end

worker_setting(cpu) = something(cpu, 0) == 0 ? nothing : "$cpu workers" # 0 is the default of HMMER

"""
    hmmfetch(hmmfile, key; O=false)
    hmmfetch(hmmfile, keyfile; f=true)
    hmmfetch(hmmfile; index=true)

Retrieve the profile HMM with name or accession `key` from `hmmfile`; with `f=true`, all those
with a name or accession in `keyfile`, which has one on each line. Lines that start with `#`, what
follows the first word of a line, and keys that are not in `hmmfile` are ignored.

Returns a named tuple `(; o)` with the path of a file with the models. It is a temporary file,
unless `O=true`, which writes the model to a file named `key` in the current directory.

With `index=true`, make an index that lets later calls find models quickly. It is a file next to
`hmmfile`, with the extension `.ssi`, and its path is also returned: `(; o, ssi)`. If there is an
index, from here or from [`hmmpress`](@ref), all the keys must be in `hmmfile`, and models are
written in the order of the keys. An index older than `hmmfile` is ignored.

To get a model as a Julia object, see [`fetch_hmm`](@ref).
"""
function hmmfetch(hmmfile, key = nothing; f::Bool = false, O::Bool = false, index::Bool = false)
    exclusive(; f, O, index)
    index == isnothing(key) || throw(ArgumentError("a key is needed, except with option `index`"))
    if isnothing(key)
        models, accessions = index_hmms(hmmfile)
        ssi = string(hmmfile, ".ssi")
        (; o) = with_output_files(:o) do (; o), _
            write_index_summary(o, "Indexed", models, accessions)
            println(o, "SSI index written to file ", ssi)
        end
        return (; o, ssi)
    end
    f && check_standard_input(hmmfile, key)
    hmms = f ? fetch_hmms(hmmfile, read_keys(key)) : fetch_hmm(hmmfile, key)
    if O
        write_hmm(key, hmms)
        return (; o = key)
    end
    return with_output_files((files, _) -> write_hmm(files.o, hmms), :o)
end

"The names in a file of keys: the first word of each line, without comments."
function read_keys(keyfile)
    keys, seen = String[], Set{String}()
    for line in eachsplit(String(read_file(keyfile)), '\n')
        words = split(line)
        (isempty(words) || startswith(words[1], '#')) && continue
        words[1] in seen && fail("HMM key ", words[1], " occurs more than once in file ", input_name(keyfile))
        push!(seen, words[1])
        push!(keys, words[1])
    end
    return keys
end

"""
    hmmalign(hmmfile, seqfile; options...)

Align the sequences in `seqfile` to the profile HMM in `hmmfile`.

Returns a named tuple `(; o)` with the path of the alignment.

Keyword arguments mirror the command-line options of the `hmmalign` program:
- `mapali`: file with the alignment that the model was built from, to include it in the result
- `trim`: leave out residues that are not aligned at either end of the sequences
- `amino`, `dna`, `rna`: assert the alphabet of the model and the sequences
- `informat`: format of `seqfile`; by default it is detected
- `outformat`: format of the alignment; Stockholm by default

To get the alignment as a Julia object, see [`align`](@ref).
"""
function hmmalign(
        hmmfile, seqfile; mapali = nothing, trim::Bool = false, amino::Bool = false, dna::Bool = false, rna::Bool = false,
        informat = nothing, outformat = nothing,
    )
    check_standard_input(hmmfile, seqfile)
    format = known_format(MSA_FORMATS, something(outformat, "stockholm"), "output MSA file")
    abc = asserted_alphabet(amino, dna, rna)
    hmm = read_hmm(hmmfile)
    isnothing(abc) || hmm.abc === abc ||
        fail("HMM in ", input_name(hmmfile), " is not in the expected ", alphabet_name(abc), " alphabet")
    msa = align(hmm, seqfile; format = informat, mapali, trim)
    return with_output_files((files, _) -> write_msa(files.o, msa, format), :o)
end

"""
    hmmemit(hmmfile; options...)

Sample sequences from each profile HMM in `hmmfile`, or write their consensus sequences.

Returns a named tuple `(; o)` with the path of the sequences, in FASTA format, or of the
alignments, in Stockholm format, with the option `a`.

Keyword arguments mirror the command-line options of the `hmmemit` program:
- `N=1`: number of sequences to sample from each model
- `a`: sample an alignment
- `c`: write a consensus sequence, with the most probable residue at each position
- `C`: write a consensus sequence where residues with a probability below `minl=0.0` are `x` (`n`
  for nucleic acids), and those with a probability of at least `minu=0.0` are in upper case
- `p`: sample from the profile used in searches, which includes unaligned residues, instead of the
  core model
- `L=400`: with `p`, length of sequence for which the profile is configured
- `local`, `unilocal`, `glocal`, `uniglocal`: with `p`, mode of the profile; `local` by default.
  Since `local` is a keyword of Julia, it is written `var"local"=true`.
- `seed=0`: seed of the random numbers; 0 picks an arbitrary one

To get the sequences as Julia objects, see [`emit`](@ref), [`emit_alignment`](@ref) and
[`consensus`](@ref).
"""
function hmmemit(
        hmmfile; N = nothing, a::Bool = false, c::Bool = false, C::Bool = false, p::Bool = false, L = nothing, minl = nothing, minu = nothing,
        var"local"::Bool = false, unilocal::Bool = false, glocal::Bool = false, uniglocal::Bool = false, seed = 0,
    )
    exclusive(; a, c, C, p)
    exclusive(; N, c, C)
    exclusive(; var"local", unilocal, glocal, uniglocal)
    requires(p || !(var"local" || unilocal || glocal || uniglocal) && isnothing(L), "the mode and length of the profile", :p)
    requires(C || isnothing(minl) && isnothing(minu), "`minl` and `minu`", :C)
    n = something(N, 1)
    check_option(n > 0, :N, "positive")
    check_fraction(minl, :minl)
    check_fraction(minu, :minu)
    mode = unilocal ? :unilocal : glocal ? :glocal : uniglocal ? :uniglocal : :local
    rng = KnuthRNG(seed)
    return with_output_files(:o) do files, _
        io = files.o
        for hmm in HMMReader(hmmfile)
            if a
                write_msa(io, emit_alignment(rng, hmm, n), "stockholm")
            elseif c || C
                sq = consensus(hmm; minl = something(minl, 0.0), minu = something(minu, 0.0))
                c && map!(upperbyte, sq.residues, sq.residues)
                write_fasta(io, sq)
            else
                write_buffered(write_fasta, io, emitted(rng, hmm, n; profile = p, mode, L = something(L, 400)))
            end
        end
    end
end

"""
    hmmconvert(hmmfile; options...)

Convert profile HMMs to another format. `hmmfile` can be in any format of HMMER3, or in the ASCII
format of HMMER2.

Returns a named tuple `(; o)` with the path of the converted file.

Keyword arguments mirror the command-line options of the `hmmconvert` program:
- `a`: write the ASCII format of HMMER3 (the default)
- `b`: write the binary format of HMMER3
- `var"2"`: write the ASCII format of HMMER2, in its `ls` (glocal) mode. Written as `var"2"=true`.
- `outfmt`: write an older version of the format of HMMER3, from `"3/a"` to `"3/f"`, the current one
"""
function hmmconvert(hmmfile; a::Bool = false, b::Bool = false, var"2"::Bool = false, outfmt = nothing)
    exclusive(; a, b, var"2")
    exclusive(; var"2", outfmt)
    format = var"2" ? "2" : something(outfmt, "3/f")
    return with_output_files((files, _) -> write_hmm(files.o, HMMReader(hmmfile); format, binary = b), :o)
end

"""
    hmmstat(hmmfile)

Summary statistics of each profile HMM in `hmmfile`.

Returns a named tuple `(; o)` with the path of a table. Its columns are the number, name and
accession of the model, the number of sequences and effective number of sequences it was built
from, its length, and the statistics described in [`model_statistics`](@ref), which gives them as
numbers.
"""
function hmmstat(hmmfile)
    return with_output_files(:o) do files, _
        io = files.o
        write_banner(io, "hmmstat", "display summary statistics for a profile file")
        columns = ("idx", "name", "accession", "nseq", "eff_nseq", "M", "relent", "info", "p relE", "compKL")
        widths = (-4, -20, -12, 8, 8, 6, 6, 6, 6, 6)
        pad(s, w) = w < 0 ? rpad(s, -w) : lpad(s, w)
        println(io, "#\n# ", join(map(pad, columns, widths), ' '))
        println(io, "# ", join(("-"^abs(w) for w in widths), ' '))
        for (i, hmm) in enumerate(HMMReader(hmmfile))
            s = model_statistics(hmm)
            @printf(
                io, "%-6d %s %s %8d %8.2f %6d", i, padright(hmm.name, 20),
                padright(something(hmm.acc, "-"), 12), hmm.nseq, hmm.eff_nseq, hmm.M
            )
            println(io, c_numbers(@sprintf(" %6.2f %6.2f %6.2f %6.2f", s.relent, s.info, s.position_relent, s.composition_kld)))
        end
    end
end

"""
    hmmlogo(hmmfile; options...)

The data to draw a logo of the first profile HMM in `hmmfile`.

Returns a named tuple `(; o)` with the path of a text file. It has the height of each residue at each
position and, in parentheses, the relative entropy of the position; then, for each position, the
probability of an insertion after it, the expected length of the insertion, and the probability that
the position is not deleted.

Keyword arguments mirror the command-line options of the `hmmlogo` program:
- `height_relent_all`: the relative entropy of a position is divided among all residues (the default)
- `height_relent_abovebg`: it is divided among the residues that are more probable than in the
  background
- `height_score`: the height of a residue is its score
- `no_indel`: leave out the values about insertions and deletions

To get the data as numbers, see [`logo`](@ref).
"""
function hmmlogo(
        hmmfile; height_relent_all::Bool = false, height_relent_abovebg::Bool = false, height_score::Bool = false, no_indel::Bool = false,
    )
    exclusive(; height_relent_all, height_relent_abovebg, height_score)
    hmm = read_next(HMMReader(hmmfile))
    isnothing(hmm) && fail("no HMM found in ", input_name(hmmfile))
    l = logo(hmm; height = height_score ? :score : height_relent_abovebg ? :relent_abovebg : :relent_all)
    return with_output_files(:o) do files, _
        io = files.o
        number(x) = isinf(x) ? "  -inf" : @sprintf("%6.3f", x)
        height_score || @printf(io, "max expected height = %.2f\n", l.max_height)
        println(io, "Residue heights")
        for k in 1:(hmm.M)
            print(io, k, ": ")
            foreach(x -> print(io, number(x), ' '), view(l.heights, :, k))
            height_score || print(io, " (", number(l.relent[k]), ')')
            println(io)
        end
        if !no_indel
            println(io, "Indel values")
            for k in 1:(hmm.M)
                @printf(io, "%d: %6.3f %6.3f %6.3f\n", k, l.insert_probability[k], l.insert_length[k], l.occupancy[k])
            end
        end
    end
end

"Ranges from a string such as `10-20,30-40`; from and to can be separated by any text."
function parse_ranges(s::AbstractString)
    return map(eachsplit(s, ','; keepempty = false)) do range
        m = match(r"^(\d+)\D+(\d*)$", range)
        isnothing(m) && fail("Range flags take coords <from>..<to>; ", range, " not recognized")
        from, to = parse(Int, m[1]), something(tryparse(Int, m[2]), 0)
        from <= to || fail("In range (", range, ") <from> can not be larger than <to>")
        from:to
    end
end
parse_ranges(r::AbstractUnitRange{<:Integer}) = [r]
parse_ranges(ranges) = ranges
show_ranges(s::AbstractString) = s
show_ranges(ranges) = join(("$(first(r))-$(last(r))" for r in parse_ranges(ranges)), ',')

"""
    alimask(msafile; modelrange, options...)
    alimask(msafile; alirange, options...)
    alimask(msafile; model2ali, options...)
    alimask(msafile; ali2model, options...)

Mask some columns of the alignment in `msafile`, so that models built from it ignore their residues.
Instead of the alignment, with `model2ali` and `ali2model`, write the correspondence between
positions of a model and columns of the alignment.

Returns a named tuple with the paths of the output files:
- `postmsafile`: the alignment with the mask, if there is one
- `o`: summary, which includes the correspondence

Keyword arguments mirror the command-line options of the `alimask` program. One of these is needed.
Ranges are a string such as `"10-20,30-40"`, a range of integers, or a vector of them:
- `modelrange`: mask these positions of the model
- `alirange`: mask these columns of the alignment
- `model2ali`: which columns correspond to these positions
- `ali2model`: which positions correspond to these columns

Others are:
- `appendmask`: add to the mask of the alignment, instead of replacing it
- `informat`, `outformat`: format of `msafile`, which is detected by default, and of the result,
  Stockholm by default
- `amino`, `dna`, `rna`, `fast`, `hand`, `symfrac`, `fragthresh`, `wpb`, `wgsc`, `wblosum`, `wid`, `wnone`,
  `seed`: as in [`hmmbuild`](@ref). Use the same ones to build the model.

To mask an alignment in memory, see [`mask`](@ref).
"""
function alimask(
        msafile; modelrange = nothing, alirange = nothing, model2ali = nothing, ali2model = nothing, appendmask::Bool = false,
        amino::Bool = false, dna::Bool = false, rna::Bool = false, fast::Bool = false, hand::Bool = false, symfrac = nothing, fragthresh = nothing,
        wpb::Bool = false, wgsc::Bool = false, wblosum::Bool = false, wnone::Bool = false, wid = nothing,
        informat = nothing, outformat = nothing, seed = nothing,
    )
    count(!isnothing, (modelrange, alirange, model2ali, ali2model)) == 1 ||
        throw(ArgumentError("give one of `modelrange`, `alirange`, `model2ali` and `ali2model`"))
    ranges = parse_ranges(something(modelrange, alirange, model2ali, ali2model))
    options = build_options(; fast, hand, symfrac, fragthresh, wpb, wgsc, wblosum, wnone, wid, seed)
    format = known_format(MSA_FORMATS, something(outformat, "stockholm"), "output MSA file")
    abc = asserted_alphabet(amino, dna, rna)
    msafile == "-" && isnothing(informat) && fail("Must specify informat to read the alignment from stdin ('-')")
    msa = read_msa(msafile; format = informat, abc = something(abc, :guess))
    masks = !isnothing(modelrange) || !isnothing(alirange)
    return with_output_files((masks ? (:postmsafile, :o) : (:o,))...) do files, paths
        io = files.o
        write_banner(io, "alimask", "append modelmask line to a multiple sequence alignment")
        write_settings(
            io, 36, (
                "input alignment file" => input_name(msafile),
                "output alignment file" => get(paths, :postmsafile, nothing),
                "alignment range" => maybe(show_ranges, alirange),
                "model range" => maybe(show_ranges, modelrange),
                "add to existing mask" => appendmask ? "[on]" : nothing,
            )
        )
        write_settings(io, 35, ("ali ranges for model range" => maybe(show_ranges, model2ali), "model ranges for ali range" => maybe(show_ranges, ali2model)))
        write_settings(
            io, 36, (
                "output directed to file" => paths.o,
                "input alignment is asserted as" => asserted_name(abc),
                build_settings(options, nothing)...,
            )
        )
        print(io, RULE, "\n\n")
        if masks
            write_msa(files.postmsafile, mask!(msa, ranges, isnothing(modelrange) ? nothing : options, appendmask), format)
        else
            isnothing(ali2model) || check_ranges(ranges, msa.alen, "alignment length")
            columns = match_columns!(msa, options)
            isnothing(ali2model) && check_ranges(ranges, length(columns), "computed model length")
            isnothing(ali2model) ? write_model2ali(io, ranges, columns) : write_ali2model(io, ranges, columns)
        end
    end
end

function write_model2ali(io::IO, ranges, columns)
    println(io, "model coordinates     alignment coordinates")
    for r in ranges
        @printf(io, "%8d..%-8d -> %8d..%-8d\n", first(r), last(r), columns[first(r)], columns[last(r)])
    end
    return
end

function write_ali2model(io::IO, ranges, columns)
    println(io, "alignment coordinates     model coordinates")
    for r in ranges
        from = searchsortedfirst(columns, first(r))
        to = searchsortedlast(columns, last(r))
        if from > to
            @printf(io, "   %8d..%-8d ->       -..-  (no map)\n", first(r), last(r))
        else
            @printf(io, "   %8d..%-8d -> %8d..%-8d\n", columns[from], columns[to], from, to)
        end
    end
    return
end

"""
    hmmsim(hmmfile; options...)

Score random sequences with each profile HMM in `hmmfile`, and fit the distributions of their scores.

Returns a named tuple with the paths of the output files:
- `o`: table with a row for each model
- `efile`: E-value of each sequence by rank
- `ffile`: number and fraction of the sequences that have a P-value below `pthresh`;
  empty with `fwd`, as in HMMER 3.4
- `pfile`: observed and fitted probabilities of scores above each value
- `xfile`: scores, as binary 64-bit floating point numbers
- `afile`: length and score of the best alignment of each sequence; only with the option `a`

The columns of the table are the name of the model; the fraction of the scores used in the fit; the
location and slope of the distribution, and the E-value of the 10th best score, which should be about
10; the location for a slope of log 2, and the same E-value; the location for the slope that HMMER
uses, and the same E-value (not for Forward scores); the location and slope that HMMER uses, and the
same E-value; and with the option `a`, the mean and standard deviation of the length of alignments.

Keyword arguments mirror the command-line options of the `hmmsim` program:
- `a`: also obtain lengths of Viterbi alignments
- `v`: write the scores before the table
- `L=100`, `N=1000`: length and number of the random sequences
- `fs`, `sw`, `ls`, `s`: multihit local (the default), unihit local, multihit glocal, or unihit
  glocal alignment
- `vit`, `fwd`, `hyb`, `msv`: score with the Viterbi algorithm (the default), or the Forward, Hybrid
  or MSV algorithms
- `fast`: use the algorithms of database searches, which are less precise
- `tmin=0.02`, `tmax=0.02`, `tpoints=1`: range and number of the fractions of the best Forward scores
  that are used for fits. They are evenly spaced in logarithmic scale, or linearly with `tlinear`.
- `EmL`, `EmN`, `EvL`, `EvN`, `EfL`, `EfN`, `Eft`: as in [`hmmbuild`](@ref)
- `seed=0`: seed of the random numbers; 0 picks an arbitrary one
- `bgflat`: uniform background frequencies
- `bgcomp`: background frequencies equal to the average composition of the model
- `x_no_lengthmodel`: don't adjust the model to the length of the sequences
- `nu=2.0`: with `msv`, expected number of alignments in each sequence
- `pthresh=0.02`: threshold for `ffile`

To get the scores as numbers, see [`simulate_scores`](@ref).
"""
function hmmsim(
        hmmfile; a::Bool = false, v::Bool = false, L::Integer = 100, N::Integer = 1000,
        fs::Bool = false, sw::Bool = false, ls::Bool = false, s::Bool = false,
        vit::Bool = false, fwd::Bool = false, hyb::Bool = false, msv::Bool = false, fast::Bool = false,
        tmin::Real = 0.02, tmax::Real = 0.02, tpoints::Integer = 1, tlinear::Bool = false,
        EmL::Integer = 200, EmN::Integer = 200, EvL::Integer = 200, EvN::Integer = 200, EfL::Integer = 100, EfN::Integer = 200, Eft::Real = 0.04,
        seed::Integer = 0, bgflat::Bool = false, bgcomp::Bool = false, x_no_lengthmodel::Bool = false, nu = nothing, pthresh::Real = 0.02,
    )
    started = time()
    exclusive(; fs, sw, ls, s)
    exclusive(; vit, fwd, hyb, msv)
    exclusive(; bgflat, bgcomp)
    requires(msv || isnothing(nu), "`nu`", :msv)
    a && exclusive(; a, fwd, hyb, msv, fast)
    check_option(N >= 10, :N, "at least 10")
    options = SimulationOptions(;
        n = N, L, fast, algorithm = fwd ? :forward : hyb ? :hybrid : msv ? :msv : :viterbi,
        mode = sw ? :unilocal : ls ? :glocal : s ? :uniglocal : :local, nu = something(nu, 2.0),
        length_model = !x_no_lengthmodel, background = bgflat ? :uniform : bgcomp ? :composition : :standard,
    )
    masses = tail_masses(tmin, tmax, tpoints, tlinear)
    rng = MersenneRNG(seed)
    return with_output_files(:o, :efile, :ffile, :pfile, :xfile, (a ? (:afile,) : ())...) do files, _
        for hmm in HMMReader(hmmfile)
            seed!(rng, seed) # so that the results for a model don't depend on others
            bg = simulation_background(hmm, options)
            lambda = calibrated_lambda(hmm, bg)
            location = if hyb
                0.0
            else
                p = SearchProfile(hmm, bg)
                fwd ? calibrate_forward(rng, p, copy(bg), EfL, EfN, lambda, Eft) :
                    msv ? calibrate_msv(rng, p, copy(bg), EmL, EmN, lambda) :
                    calibrate_viterbi(rng, p, copy(bg), EvL, EvN, lambda)
            end
            scores, lengths = simulate_scores(rng, hmm, bg, options, Threads.nthreads(); lengths = a)
            all(isfinite, scores) || fail("some sequences have no alignment to model ", hmm.name)
            if !fwd
                # the hybrid algorithm has no estimate of its location
                surv = hyb ? exp_surv : gumbel_surv
                passing = count(x -> surv(x, location, lambda) <= pthresh, scores)
                @printf(files.ffile, "%s\t%d\t%.4f\n", hmm.name, passing, passing / N)
            end
            a && foreach((len, x) -> @printf(files.afile, "%d  %.3f\n", len, x), lengths, scores)
            v && foreach(x -> @printf(files.o, "%.3f\n", x), scores)
            write(files.xfile, scores)
            (fwd ? write_tail_fits : write_gumbel_fits)(files.o, files.pfile, files.efile, hmm.name, scores, location, lambda, fwd ? masses : lengths)
        end
        write_times(files.o, time() - started)
    end
end

"""
The numbers in `s` as C prints them, which differ for infinity and for those that are not defined.
The latter, from 0/0, are negative on x86-64. A space before makes room for the sign.
"""
c_numbers(s) = replace(s, " NaN" => "-nan", "NaN" => "-nan", "Inf" => "inf")

"Fractions of the best scores to fit."
function tail_masses(tmin::Real, tmax::Real, tpoints::Integer, linear::Bool)
    0 < tmin <= tmax <= 1 || throw(ArgumentError("`tmin` and `tmax` must be between 0 and 1, in increasing order"))
    check_option(tpoints > 0, :tpoints, "positive")
    masses = [Float64(tmin)]
    tpoints == 1 && return masses
    step = linear ? (tmax - tmin) / (tpoints - 1) : exp(log(tmax / tmin) / (tpoints - 1))
    while true
        mass = linear ? last(masses) + step : last(masses) * step
        (mass <= tmax + 1.0e-7 && mass > last(masses)) || return masses
        push!(masses, min(mass, 1.0))
    end
    return
end

# The constant that hmmsim has for log 2
const HMMSIM_LOG2 = 0.693147

"Fit a Gumbel distribution to the scores, and write the results."
function write_gumbel_fits(io::IO, pfile::IO, efile::IO, name, scores, pmu, plambda, lengths)
    n = length(scores)
    sorted = sort(scores)
    tenth = sorted[end - 9]
    evalue(mu, lambda) = n * gumbel_surv(tenth, mu, lambda)
    mu, lambda = gumbel_fit(scores)
    fixed = gumbel_fit_mu(scores, HMMSIM_LOG2)
    corrected = gumbel_fit_mu(scores, plambda)
    print(io, padright(name, 20), ' ')
    for x in (
            1.0, mu, lambda, evalue(mu, lambda), fixed, evalue(fixed, HMMSIM_LOG2),
            corrected, evalue(corrected, plambda), pmu, plambda, evalue(pmu, plambda),
        )
        print(io, c_numbers(@sprintf(" %8.4f", x)))
    end
    if !isempty(lengths)
        total, squares = Float64(sum(lengths)), Float64(sum(abs2, lengths))
        @printf(io, " %8.4f %8.4f", total / n, sqrt(abs((squares - total * total / n) / (n - 1))))
    end
    println(io)
    write_survival(pfile, sorted)
    for (m, l) in ((mu, lambda), (fixed, HMMSIM_LOG2))
        write_curve(x -> gumbel_surv(x, m, l), pfile, first(sorted) - 5, last(sorted) + 5)
    end
    return write_evalues(x -> n * gumbel_surv(x, pmu, plambda), efile, name, sorted)
end

"Fit exponential distributions to fractions `masses` of the best scores, and write the results."
function write_tail_fits(io::IO, pfile::IO, efile::IO, name, scores, ptau, plambda, masses)
    n = length(scores)
    sorted = sort(scores)
    tenth = sorted[end - 9]
    mu = lambda = 0.0
    for mass in masses
        tail = view(sorted, (n - trunc(Int, n * mass) + 1):n)
        isempty(tail) && fail("there are no scores to fit in a fraction ", mass, " of ", n)
        mu = first(tail)
        lambda = 1 / (sum(x -> x - mu, tail) / length(tail))
        print(io, padright(name, 20), ' ')
        for x in (
                mass, mu, lambda, n * mass * exp_surv(tenth, mu, lambda), mu, n * mass * exp_surv(tenth, mu, HMMSIM_LOG2),
                ptau, plambda, n * exp_surv(tenth, ptau, plambda),
            )
            print(io, c_numbers(@sprintf(" %8.4f", x)))
        end
        println(io)
    end
    write_survival(pfile, sorted)
    for l in (lambda, HMMSIM_LOG2)
        write_curve(x -> exp_surv(x, mu, l), pfile, mu, last(sorted) + 5)
    end
    return write_evalues(x -> n * exp_surv(x, ptau, plambda), efile, name, sorted)
end

"Write the fraction of scores above each multiple of 0.2."
function write_survival(io::IO, sorted::Vector{Float64})
    n = length(sorted)
    bin(x) = ceil(Int, (x + 50) / 0.2 - 1)
    bins = map(bin, sorted)
    bins[end - 1] == bins[end] && @printf(io, "%f\t%g\n", last(sorted), 1 / n)
    for i in n:-1:1
        i > 1 && bins[i - 1] == bins[i] && continue
        @printf(io, "%f\t%g\n", 0.2 * bins[i] - 50, (n - i + 1) / n)
    end
    return println(io, '&')
end

function write_curve(f, io::IO, from::Float64, to::Float64)
    x = from
    while x <= to
        print(io, c_numbers(@sprintf("%f\t%g\n", x, f(x))))
        x += 0.1
    end
    return println(io, '&')
end

"Write the E-values of the best scores."
function write_evalues(evalue, io::IO, name, sorted::Vector{Float64})
    println(io, "# ", name)
    for i in 1:min(1000, length(sorted))
        @printf(io, "%d %g\n", i, evalue(sorted[end - i + 1]))
    end
    return println(io, '&')
end
