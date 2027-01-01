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

write_settings(io::IO, width::Int, settings) = foreach(settings) do (what, value)
    isnothing(value) || print(io, padright("# $what:", width), value, '\n')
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
    requires(!hand || isnothing(symfrac), "`symfrac`", :fast)
    requires(wblosum || isnothing(wid), "`wid`", :wblosum)
    requires(eclust || isnothing(eid), "`eid`", :eclust)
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

"Check a condition for using an option: that `flag` is set."
requires(ok::Bool, what, flag) = ok || throw(ArgumentError("$what requires `$flag=true`"))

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
    hmmsearch(hmmfile, seqdb; Z=nothing, E=nothing, cpu=nothing)

Search the sequence database `seqdb` with the profile HMMs in `hmmfile`.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with alignments
- `A`: multiple alignment of all significant hits
- `tblout`: table of sequences with hits
- `domtblout`: table of domains

Keyword arguments mirror the command-line options of the `hmmsearch` program:
- `Z`: number of sequences to assume in the calculation of E-values
- `E`: report sequences with E-values up to this one; 10 by default
- `cpu`: number of threads to use; by default, all the threads of the Julia session

To get the hits as Julia objects, see [`search`](@ref).
"""
function hmmsearch(hmmfile, seqdb; Z=nothing, E=nothing, cpu=nothing)
    hmms = HMMReader(hmmfile)
    isfile(seqdb) || fail("Failed to open sequence file ", seqdb, " for reading")
    paths = with_output_files(4) do files, io, alignment, tblout, domtblout
        names = ("o", "A", "tblout", "domtblout")
        write_banner(io, "hmmsearch", "search profile(s) against a sequence database")
        write_settings(io, 35, (
            "query HMM file" => hmmfile,
            "target sequence database" => seqdb,
            "output directed to file" => files[1],
            "MSA of all hits saved to file" => files[2],
            "per-seq hits tabular output" => files[3],
            "per-dom hits tabular output" => files[4],
            "sequence reporting threshold" => isnothing(E) ? nothing : "E-value <= $(general_format(E, 6))",
            "sequence search space set to" => isnothing(Z) ? nothing : @sprintf("%.0f", Z),
            "number of worker threads" => cpu,
        ))
        print(io, RULE, "\n\n")
        header = true
        threads = something(cpu, Threads.nthreads())
        search(hmms, seqdb; E=something(E, 10.0), Z, threads) do result
            write_results(io, result)
            msa = MSA(result)
            if isnothing(msa)
                println(io, "# No hits satisfy inclusion thresholds; no alignment saved")
            else
                write_msa(alignment, msa, "stockholm")
                println(io, "# Alignment of ", nseq(msa), " hits satisfying inclusion thresholds saved to: ", files[2])
            end
            write_target_table(tblout, result; header)
            write_domain_table(domtblout, result; header)
            header = false
        end
        println(io, "[ok]")
        options = ["-o" => files[1], "-A" => files[2], "--tblout" => files[3], "--domtblout" => files[4], "-E" => E, "-Z" => Z, "--cpu" => cpu]
        command = join(("hmmsearch", ("$k $v" for (k, v) in options if !isnothing(v))..., hmmfile, seqdb), ' ')
        foreach(table -> write_table_tail(table, hmmfile, seqdb, command), (tblout, domtblout))
    end
    o, A, tblout, domtblout = paths
    return (; o, A, tblout, domtblout)
end

"""
    hmmfetch(hmmfile, key; O=false)
    hmmfetch(hmmfile, keyfile; f=true)

Retrieve the profile HMM with name or accession `key` from `hmmfile`; with `f=true`, all those
with a name or accession in `keyfile`, which has one on each line. Lines that start with `#`, what
follows the first word of a line, and keys that are not in `hmmfile` are ignored.

Returns a named tuple `(; o)` with the path of a file with the models. It is a temporary file,
unless `O=true`, which writes the model to a file named `key` in the current directory.

To get a model as a Julia object, see [`fetch_hmm`](@ref).
"""
function hmmfetch(hmmfile, key; f::Bool=false, O::Bool=false)
    exclusive(; f, O)
    f && check_standard_input(hmmfile, key)
    hmms = f ? fetch_hmms(hmmfile, read_keys(key)) : fetch_hmm(hmmfile, key)
    if O
        write_hmm(key, hmms)
        return (; o=key)
    end
    o, = with_output_files((_, io) -> write_hmm(io, hmms), 1)
    return (; o)
end

"The names in a file of keys: the first word of each line, without comments."
function read_keys(keyfile)
    keys = Set{String}()
    for line in eachsplit(String(read_file(keyfile)), '\n')
        words = split(line)
        (isempty(words) || startswith(words[1], '#')) && continue
        words[1] in keys && fail("HMM key ", words[1], " occurs more than once in file ", input_name(keyfile))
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
    hmmfile, seqfile; mapali=nothing, trim::Bool=false, amino::Bool=false, dna::Bool=false, rna::Bool=false,
    informat=nothing, outformat=nothing,
)
    check_standard_input(hmmfile, seqfile)
    format = format_symbol(MSA_FORMATS, something(outformat, "stockholm"))
    isnothing(format) && fail(outformat, " is not a recognized output MSA file format")
    abc = asserted_alphabet(amino, dna, rna)
    hmm = read_hmm(hmmfile)
    isnothing(abc) || hmm.abc === abc ||
        fail("HMM in ", input_name(hmmfile), " is not in the expected ", alphabet_name(abc), " alphabet")
    msa = align(hmm, seqfile; format=informat, mapali, trim)
    o, = with_output_files((_, io) -> write_msa(io, msa, format), 1)
    return (; o)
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
    hmmfile; N=nothing, a::Bool=false, c::Bool=false, C::Bool=false, p::Bool=false, L=nothing, minl=nothing, minu=nothing,
    var"local"::Bool=false, unilocal::Bool=false, glocal::Bool=false, uniglocal::Bool=false, seed=0,
)
    exclusive(; a, c, C, p)
    exclusive(; N=!isnothing(N), c, C)
    exclusive(; var"local", unilocal, glocal, uniglocal)
    requires(p || !(var"local" || unilocal || glocal || uniglocal) && isnothing(L), "the mode and length of the profile", :p)
    requires(C || isnothing(minl) && isnothing(minu), "`minl` and `minu`", :C)
    n = something(N, 1)
    n > 0 || throw(ArgumentError("N must be positive"))
    for (name, x) in (("minl", minl), ("minu", minu))
        isnothing(x) || 0 <= x <= 1 || throw(ArgumentError("$name must be between 0 and 1"))
    end
    mode = unilocal ? :unilocal : glocal ? :glocal : uniglocal ? :uniglocal : :local
    rng = KnuthRNG(seed)
    o, = with_output_files(1) do _, io
        for hmm in HMMReader(hmmfile)
            if a
                write_msa(io, emit_alignment(rng, hmm, n), "stockholm")
            elseif c || C
                sq = consensus(hmm; minl=something(minl, 0.0), minu=something(minu, 0.0))
                c && map!(upperbyte, sq.residues, sq.residues)
                write_fasta(io, sq)
            else
                foreach(sq -> write_fasta(io, sq), emit(rng, hmm, n; profile=p, mode, L=something(L, 400)))
            end
        end
    end
    return (; o)
end

"""
    hmmconvert(hmmfile; options...)

Convert profile HMMs to another format. `hmmfile` can be in any format of HMMER3, or in the ASCII
format of HMMER2.

Returns a named tuple `(; o)` with the path of the converted file.

Keyword arguments mirror the command-line options of the `hmmconvert` program:
- `a`: write the ASCII format of HMMER3 (the default)
- `var"2"`: write the ASCII format of HMMER2, in its `ls` (glocal) mode. Written as `var"2"=true`.
- `outfmt`: write an older version of the format of HMMER3, from `"3/a"` to `"3/f"`, the current one
"""
function hmmconvert(hmmfile; a::Bool=false, var"2"::Bool=false, outfmt=nothing)
    exclusive(; a, var"2")
    exclusive(; var"2", outfmt=!isnothing(outfmt))
    format = var"2" ? "2" : something(outfmt, "3/f")
    o, = with_output_files((_, io) -> write_hmm(io, HMMReader(hmmfile); format), 1)
    return (; o)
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
    o, = with_output_files(1) do _, io
        write_banner(io, "hmmstat", "display summary statistics for a profile file")
        columns = ("idx", "name", "accession", "nseq", "eff_nseq", "M", "relent", "info", "p relE", "compKL")
        widths = (-4, -20, -12, 8, 8, 6, 6, 6, 6, 6)
        pad(s, w) = w < 0 ? rpad(s, -w) : lpad(s, w)
        println(io, "#\n# ", join(map(pad, columns, widths), ' '))
        println(io, "# ", join(("-"^abs(w) for w in widths), ' '))
        for (i, hmm) in enumerate(HMMReader(hmmfile))
            s = model_statistics(hmm)
            @printf(io, "%-6d %s %s %8d %8.2f %6d %6.2f %6.2f %6.2f %6.2f\n", i, padright(hmm.name, 20),
                padright(something(hmm.acc, "-"), 12), hmm.nseq, hmm.eff_nseq, hmm.M,
                s.relent, s.info, s.position_relent, s.composition_kld)
        end
    end
    return (; o)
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
    hmmfile; height_relent_all::Bool=false, height_relent_abovebg::Bool=false, height_score::Bool=false, no_indel::Bool=false,
)
    exclusive(; height_relent_all, height_relent_abovebg, height_score)
    hmm = next_hmm!(HMMReader(hmmfile))
    isnothing(hmm) && fail("no HMM found in ", input_name(hmmfile))
    l = logo(hmm; height=height_score ? :score : height_relent_abovebg ? :relent_abovebg : :relent_all)
    o, = with_output_files(1) do _, io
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
    return (; o)
end

"Ranges from a string such as `10-20,30-40`; from and to can be separated by any text."
function parse_ranges(s::AbstractString)
    return map(eachsplit(s, ','; keepempty=false)) do range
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
    msafile; modelrange=nothing, alirange=nothing, model2ali=nothing, ali2model=nothing, appendmask::Bool=false,
    amino::Bool=false, dna::Bool=false, rna::Bool=false, fast::Bool=false, hand::Bool=false, symfrac=nothing, fragthresh=nothing,
    wpb::Bool=false, wgsc::Bool=false, wblosum::Bool=false, wnone::Bool=false, wid=nothing,
    informat=nothing, outformat=nothing, seed=nothing,
)
    given = filter(!isnothing ∘ last, pairs((; modelrange, alirange, model2ali, ali2model)))
    length(given) == 1 ||
        throw(ArgumentError("give one of `modelrange`, `alirange`, `model2ali` and `ali2model`"))
    ranges = parse_ranges(only(values(given)))
    options = build_options(; fast, hand, symfrac, fragthresh, wpb, wgsc, wblosum, wnone, wid, seed)
    format = format_symbol(MSA_FORMATS, something(outformat, "stockholm"))
    isnothing(format) && fail(outformat, " is not a recognized output MSA file format")
    abc = asserted_alphabet(amino, dna, rna)
    msafile == "-" && isnothing(informat) && fail("Must specify informat to read the alignment from stdin ('-')")
    msa = read_msa(msafile; format=informat, abc=something(abc, :guess))
    masks = !isnothing(modelrange) || !isnothing(alirange)
    shown(r) = isnothing(r) ? nothing : show_ranges(r)
    paths = with_output_files(masks ? 2 : 1) do paths, io, files...
        write_banner(io, "alimask", "append modelmask line to a multiple sequence alignment")
        write_settings(io, 36, (
            "input alignment file" => input_name(msafile),
            "output alignment file" => masks ? paths[2] : nothing,
            "alignment range" => shown(alirange),
            "model range" => shown(modelrange),
            "add to existing mask" => appendmask ? "[on]" : nothing,
        ))
        write_settings(io, 35, ("ali ranges for model range" => shown(model2ali), "model ranges for ali range" => shown(ali2model)))
        write_settings(io, 36, (
            "output directed to file" => paths[1],
            "input alignment is asserted as" => amino ? "protein" : dna ? "DNA" : rna ? "RNA" : nothing,
            build_settings(options, nothing)...,
        ))
        print(io, RULE, "\n\n")
        if masks
            write_msa(only(files), mask!(msa, ranges, isnothing(modelrange) ? nothing : options, appendmask), format)
        else
            isnothing(ali2model) || check_ranges(ranges, msa.alen, "alignment length")
            columns = match_columns!(msa, options)
            isnothing(ali2model) && check_ranges(ranges, length(columns), "computed model length")
            isnothing(ali2model) ? write_model2ali(io, ranges, columns) : write_ali2model(io, ranges, columns)
        end
    end
    return masks ? (; postmsafile=paths[2], o=paths[1]) : (; o=paths[1])
end

function write_model2ali(io::IO, ranges, columns)
    println(io, "model coordinates     alignment coordinates")
    for r in ranges
        @printf(io, "%8d..%-8d -> %8d..%-8d\n", first(r), last(r), columns[first(r)], columns[last(r)])
    end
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
end

"""
    hmmsim(hmmfile; options...)

Score random sequences with each profile HMM in `hmmfile`, and fit the distributions of their scores.

Returns a named tuple with the paths of the output files:
- `o`: table with a row for each model
- `efile`: E-value of each sequence by rank
- `ffile`: number and fraction of the sequences that have a P-value below `pthresh`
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
    hmmfile; a::Bool=false, v::Bool=false, L::Integer=100, N::Integer=1000,
    fs::Bool=false, sw::Bool=false, ls::Bool=false, s::Bool=false,
    vit::Bool=false, fwd::Bool=false, hyb::Bool=false, msv::Bool=false, fast::Bool=false,
    tmin::Real=0.02, tmax::Real=0.02, tpoints::Integer=1, tlinear::Bool=false,
    EmL::Integer=200, EmN::Integer=200, EvL::Integer=200, EvN::Integer=200, EfL::Integer=100, EfN::Integer=200, Eft::Real=0.04,
    seed::Integer=0, bgflat::Bool=false, bgcomp::Bool=false, x_no_lengthmodel::Bool=false, nu=nothing, pthresh::Real=0.02,
)
    started = time()
    exclusive(; fs, sw, ls, s)
    exclusive(; vit, fwd, hyb, msv)
    exclusive(; bgflat, bgcomp)
    requires(msv || isnothing(nu), "`nu`", :msv)
    a && exclusive(; a, fwd, hyb, msv, fast)
    N >= 10 || throw(ArgumentError("`N` must be at least 10"))
    options = SimulationOptions(;
        n=N, L, fast, algorithm=fwd ? :forward : hyb ? :hybrid : msv ? :msv : :viterbi,
        mode=sw ? :unilocal : ls ? :glocal : s ? :uniglocal : :local, nu=something(nu, 2.0),
        length_model=!x_no_lengthmodel, background=bgflat ? :uniform : bgcomp ? :composition : :standard,
    )
    masses = tail_masses(tmin, tmax, tpoints, tlinear)
    rng = MersenneRNG(seed)
    names = (:o, :efile, :ffile, :pfile, :xfile, (a ? (:afile,) : ())...)
    paths = with_output_files(length(names)) do _, io, efile, ffile, pfile, xfile, afile...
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
            scores, lengths = simulate_scores(rng, hmm, bg, options, Threads.nthreads(); lengths=a)
            all(isfinite, scores) || fail("some sequences have no alignment to model ", hmm.name)
            # the hybrid algorithm has no estimate of its location
            surv = fwd || hyb ? exp_surv : gumbel_surv
            passing = count(x -> surv(x, location, lambda) <= pthresh, scores)
            @printf(ffile, "%s\t%d\t%.4f\n", hmm.name, passing, passing / N)
            a && foreach((len, x) -> @printf(only(afile), "%d  %.3f\n", len, x), lengths, scores)
            v && foreach(x -> @printf(io, "%.3f\n", x), scores)
            write(xfile, scores)
            (fwd ? write_tail_fits : write_gumbel_fits)(io, pfile, efile, hmm.name, scores, location, lambda, fwd ? masses : lengths)
        end
        elapsed = time() - started
        @printf(io, "# CPU time: %.2fu 0.00s %s Elapsed: %s\n", elapsed, time_string(elapsed), time_string(elapsed))
    end
    return NamedTuple{names}(Tuple(paths))
end

"Fractions of the best scores to fit."
function tail_masses(tmin::Real, tmax::Real, tpoints::Integer, linear::Bool)
    0 < tmin <= tmax <= 1 || throw(ArgumentError("`tmin` and `tmax` must be between 0 and 1, in increasing order"))
    tpoints > 0 || throw(ArgumentError("`tpoints` must be positive"))
    masses = [Float64(tmin)]
    tpoints == 1 && return masses
    step = linear ? (tmax - tmin) / (tpoints - 1) : exp(log(tmax / tmin) / (tpoints - 1))
    while true
        mass = linear ? last(masses) + step : last(masses) * step
        (mass <= tmax + 1e-7 && mass > last(masses)) || return masses
        push!(masses, min(mass, 1.0))
    end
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
        @printf(io, " %8.4f", x)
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
    write_evalues(x -> n * gumbel_surv(x, pmu, plambda), efile, name, sorted)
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
            @printf(io, " %8.4f", x)
        end
        println(io)
    end
    write_survival(pfile, sorted)
    for l in (lambda, HMMSIM_LOG2)
        write_curve(x -> exp_surv(x, mu, l), pfile, mu, last(sorted) + 5)
    end
    write_evalues(x -> n * exp_surv(x, ptau, plambda), efile, name, sorted)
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
    println(io, '&')
end

function write_curve(f, io::IO, from::Float64, to::Float64)
    x = from
    while x <= to
        @printf(io, "%f\t%g\n", x, f(x))
        x += 0.1
    end
    println(io, '&')
end

"Write the E-values of the best scores."
function write_evalues(evalue, io::IO, name, sorted::Vector{Float64})
    println(io, "# ", name)
    for i in 1:min(1000, length(sorted))
        @printf(io, "%d %g\n", i, evalue(sorted[end - i + 1]))
    end
    println(io, '&')
end
