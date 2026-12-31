# The HMMER programs: functions that read files and write files.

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

write_settings(io::IO, width::Int, settings) = foreach(settings) do (what, value)
    isnothing(value) || print(io, padright("# $what:", width), value, '\n')
end

"""
    hmmbuild(msafile; n=nothing, amino=false, dna=false, rna=false)

Build a profile HMM from each multiple sequence alignment in `msafile`.

Returns a named tuple with the paths of the output files:
- `hmmout`: the profile HMMs
- `o`: summary of the models built
- `O`: the alignments, annotated with the columns that became part of the model

Keyword arguments mirror the command-line options of the `hmmbuild` program:
- `n`: name of the model, if there is only one alignment. By default the name of the
  alignment or, if it has none, of the file.
- `amino`, `dna`, `rna`: assert the alphabet of the alignment, instead of guessing it

To build models from alignments in memory, see [`build`](@ref).
"""
function hmmbuild(msafile; n=nothing, amino::Bool=false, dna::Bool=false, rna::Bool=false)
    amino + dna + rna <= 1 || throw(ArgumentError("`amino`, `dna` and `rna` are mutually exclusive"))
    started = time()
    abc = amino ? AMINO : dna ? DNA : rna ? RNA : :guess
    msas = MSAReader(msafile; abc)
    paths = with_output_files(3) do (hmmout, o, O), hmmfile, io, processed
        write_banner(io, "hmmbuild", "profile HMM construction from multiple sequence alignments")
        write_settings(io, 36, (
            "input alignment file" => msafile,
            "output HMM file" => hmmout,
            "name (the single) HMM" => n,
            "output directed to file" => o,
            "processed alignment resaved to" => O,
            "input alignment is asserted as" => amino ? "protein" : dna ? "DNA" : rna ? "RNA" : nothing,
        ))
        print(io, RULE, "\n\n")
        write_build_header(io, msas.abc)
        count = 0
        bg = Background(msas.abc)
        for batch in Iterators.partition(msas, 4 * Threads.nthreads())
            names = [build_name(msa, n, msafile, count + i, length(batch)) for (i, msa) in enumerate(batch)]
            built = Vector{BuildResult}(undef, length(batch))
            parallel_foreach(() -> nothing, length(batch), Threads.nthreads()) do _, i
                built[i] = build_with_traces(batch[i], names[i], 42)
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
    format = format_symbol(MSA_FORMATS, something(outformat, "stockholm"))
    isnothing(format) && fail(outformat, " is not a recognized output MSA file format")
    msa = align(read_hmm(hmmfile), seqfile; format=informat)
    o, = with_output_files((_, io) -> write_msa(io, msa, format), 1)
    return (; o)
end
