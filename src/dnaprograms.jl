# The programs to search DNA.

"The model, alignment or sequence of each query in a file, as [`nhmmer`](@ref) tells them apart."
function read_dna_queries(input::Input; qformat=nothing, qsingle_seqs::Bool=false, singlemx::Bool=false, abc::Union{Alphabet,Nothing}=nothing)
    path = input_name(input)
    data = input isa IO ? maybe_gunzip(read(input)) : read_file(input)
    read_alignments(format) = collect(MSA, MSAReader(copy(data), path; format, abc=something(abc, :guess)))
    read_sequences(format) = collect(Sequence, SequenceReader(copy(data), path; format, abc=something(abc, :guess)))
    queries = if !isnothing(qformat)
        format = format_symbol(ALL_FORMATS, qformat)
        isnothing(format) && fail(qformat, " is not a recognized input sequence file format")
        haskey(MSA_FORMATS, format) && !qsingle_seqs ? read_alignments(format) : read_sequences(format)
    elseif length(data) > 5 && view(data, 1:5) == codeunits("HMMER")
        qsingle_seqs && fail("--qsingle_seqs flag is incompatible with an hmm-formatted query file")
        HMMReader(data, path)
    else
        msas = qsingle_seqs ? nothing : try
            reader = MSAReader(copy(data), path; abc=something(abc, :guess))
            reader.format => collect(MSA, reader)
        catch e
            e isa HMMERError || rethrow()
            nothing
        end
        if isnothing(msas)
            read_sequences(nothing)
        elseif msas.first !== :afa
            msas.second
        elseif nseq(only(msas.second)) == 1
            read_sequences(:fasta)
        else
            fail("Query file type could be either aligned or unaligned; please specify (--qformat [afa|fasta])")
        end
    end
    if singlemx && queries isa Vector{MSA}
        return [nseq(msa) == 1 ? Sequence(msa, 1) : msa for msa in queries]
    end
    return queries
end

"""
    nhmmer(queryfile, seqdb; options...)

Search the nucleic sequence database `seqdb` with each of the queries in `queryfile`, which can
be nucleic profile HMMs, multiple alignments or sequences.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with alignments
- `A`: multiple alignment of all significant hits
- `tblout`: table of hits
- `dfamtblout`: table of hits, in the format of Dfam
- `aliscoresout`: score of each position of each alignment
- `hmmout`: the models made from the queries, or `nothing` if they were models already

Keyword arguments mirror the command-line options of the `nhmmer` program. Options without an
argument are `true` or `false`.

What is in the files:
- `dna`, `rna`: assert the alphabet of the queries, instead of guessing it
- `qformat`, `tformat`: format of `queryfile` and of `seqdb`; by default they are detected
- `qsingle_seqs`: take each sequence of an alignment as a query of its own
- `singlemx`: make the model of an alignment with just one sequence as for a lone sequence
- `popen=0.03125`, `pextend=0.75`, `mxfile`: gap open and extend probabilities, and file with a
  score matrix, to make models from single sequences
- `w_beta`, `w_length`: see [`search_dna`](@ref)

What to report:
- `E=10`, `T`, `incE=0.01`, `incT`, `cut_ga`, `cut_nc`, `cut_tc`, `Z`: see [`search_dna`](@ref)
- `acc`: show accessions instead of names
- `noali`: leave alignments out of the main report
- `textw=120`: width of the main report; with `notextw` it has no limit

How to search:
- `max`, `F1=0.02`, `F2=3e-3`, `F3=3e-5`, `nobias`, `nonull2`, `seed=42`, `watson`, `crick`: see
  [`search_dna`](@ref)
- `cpu`: number of threads to use; by default, all the threads of the Julia session

To get the hits as Julia objects, see [`search_dna`](@ref).
"""
function nhmmer(
    queryfile, seqdb; dna::Bool=false, rna::Bool=false, qformat=nothing, tformat=nothing, qsingle_seqs::Bool=false,
    singlemx::Bool=false, popen::Real=0.03125, pextend::Real=0.75, mxfile=nothing, w_beta=nothing, w_length=nothing,
    acc::Bool=false, noali::Bool=false, textw::Integer=TEXT_WIDTH, notextw::Bool=false, cpu=nothing, search_options...,
)
    textw >= TEXT_WIDTH || throw(ArgumentError("`textw` must be at least $TEXT_WIDTH"))
    check_standard_input(queryfile, seqdb)
    abc = asserted_alphabet(false, dna, rna)
    options = DNASearchOptions(; search_options...)
    threads = something(cpu, Threads.nthreads())
    queries = read_dna_queries(queryfile; qformat, qsingle_seqs, singlemx, abc)
    scoring = nothing
    function model(query)
        query isa ProfileHMM && return query
        isnucleic(query.abc) || fail("Invalid alphabet type in query for nhmmer. Expect DNA or RNA.")
        if query isa MSA
            name = something(query.name, first(splitext(basename(input_name(queryfile)))))
            return build(query; name, filter(!isnothing ∘ last, pairs((; w_beta, w_length)))...)
        end
        isnothing(scoring) && (scoring = ScoreSystem(query.abc; popen, pextend, mxfile))
        return build(query, scoring)
    end
    target = DNATargets(seqdb; format=tformat)
    made_models = !(queries isa HMMReader)
    paths = with_output_files(6) do files, io, alignment, tblout, dfamtblout, aliscoresout, hmmout
        flags = Any[
            "-o" => files[1], "-A" => files[2], "--tblout" => files[3], "--dfamtblout" => files[4], "--aliscoresout" => files[5],
            "--hmmout" => made_models ? files[6] : nothing, "--acc" => acc, "--noali" => noali, "--notextw" => notextw,
            "--textw" => notextw ? nothing : unless(textw, TEXT_WIDTH), "--singlemx" => singlemx, "--popen" => unless(popen, 0.03125),
            "--pextend" => unless(pextend, 0.75), "--mxfile" => mxfile, search_flags(; search_options...)..., "--dna" => dna, "--rna" => rna,
            "--qformat" => qformat, "--qsingle_seqs" => qsingle_seqs, "--tformat" => tformat, "--w_beta" => w_beta, "--w_length" => w_length,
        ]
        write_banner(io, "nhmmer", "search a DNA model, alignment, or sequence against a DNA database")
        write_settings(io, 35, ("query file" => input_name(queryfile), "target sequence database" => input_name(seqdb)))
        write_flags(io, flags)
        write_settings(io, 35, ("number of worker threads" => threads,))
        print(io, RULE, "\n\n")
        header = true
        search_dna(Iterators.map(model, queries), target; w_beta, w_length, threads, search_options...) do result
            made_models && write_hmm(hmmout, result.hmm)
            write_results(io, result; acc, noali, textw=notextw ? nothing : Int(textw))
            write_target_table(tblout, result; header)
            write_dfam_table(dfamtblout, result)
            write_alignment_scores(aliscoresout, result)
            header = false
            msa = MSA(result)
            if isnothing(msa)
                println(io, "# No hits satisfy inclusion thresholds; no alignment saved")
            else
                write_msa(alignment, msa, notextw ? "pfam" : "stockholm")
                println(io, "# Alignment of ", nseq(msa), " hits satisfying inclusion thresholds saved to: ", files[2])
            end
        end
        println(io, "[ok]")
        push!(flags, "--cpu" => cpu)
        write_table_tail(tblout, input_name(queryfile), input_name(seqdb), command_line("nhmmer", flags, queryfile, seqdb); program="nhmmer")
    end
    o, A, tblout, dfamtblout, aliscoresout, hmmout = paths
    made_models || rm(hmmout)
    return (; o, A, tblout, dfamtblout, aliscoresout, hmmout=made_models ? hmmout : nothing)
end

"`nothing` if an option has its default value."
unless(x, default) = x == default ? nothing : x

"The flags of the program for the options of [`search_dna`](@ref)."
search_flags(; options...) = Pair{String,Any}[
    string(length(String(k)) == 1 ? "-" : "--", k) => v for (k, v) in options if v != get(SEARCH_DEFAULTS, k, nothing)
]
const SEARCH_DEFAULTS = (; E=10, incE=0.01, F2=3e-3, F3=3e-5, seed=42)

function command_line(program, flags, arguments...)
    words = [program]
    for (flag, value) in flags
        (value === nothing || value === false) && continue
        push!(words, flag)
        value === true || push!(words, string(value))
    end
    return join((words..., input_name.(arguments)...), ' ')
end

real_format(x) = general_format(x, 6)
# What nhmmer prints about each option that is used, in the order in which it does
const FLAG_SETTINGS = (
    "-o" => ("output directed to file:", identity),
    "-A" => ("MSA of all hits saved to file:", identity),
    "--tblout" => ("hits tabular output:", identity),
    "--dfamtblout" => ("hits output in Dfam format:", identity),
    "--aliscoresout" => ("alignment scores output:", identity),
    "--hmmout" => ("hmm output:", identity),
    "--acc" => ("prefer accessions over names:", _ -> "yes"),
    "--noali" => ("show alignments in output:", _ -> "no"),
    "--notextw" => ("max ASCII text line length:", _ -> "unlimited"),
    "--textw" => ("max ASCII text line length:", identity),
    "--singlemx" => ("Use score matrix for 1-seq MSAs:", _ -> "on"),
    "--popen" => ("gap open probability:", x -> @sprintf("%f", x)),
    "--pextend" => ("gap extend probability:", x -> @sprintf("%f", x)),
    "--mxfile" => ("subst score matrix (file):", identity),
    "-E" => ("sequence reporting threshold:", x -> "E-value <= " * real_format(x)),
    "-T" => ("sequence reporting threshold:", x -> "score >= " * real_format(x)),
    "--incE" => ("sequence inclusion threshold:", x -> "E-value <= " * real_format(x)),
    "--incT" => ("sequence inclusion threshold:", x -> "score >= " * real_format(x)),
    "--cut_ga" => ("model-specific thresholding:", _ -> "GA cutoffs"),
    "--cut_nc" => ("model-specific thresholding:", _ -> "NC cutoffs"),
    "--cut_tc" => ("model-specific thresholding:", _ -> "TC cutoffs"),
    "--max" => ("Max sensitivity mode:", _ -> "on [all heuristic filters off]"),
    "--F1" => ("SSV filter P threshold:", x -> "<= " * real_format(x)),
    "--F2" => ("Vit filter P threshold:", x -> "<= " * real_format(x)),
    "--F3" => ("Fwd filter P threshold:", x -> "<= " * real_format(x)),
    "--nobias" => ("biased composition HMM filter:", _ -> "off"),
    "--dna" => ("input query is asserted as:", _ -> "DNA"),
    "--rna" => ("input query is asserted as:", _ -> "RNA"),
    "--nonull2" => ("null2 bias corrections:", _ -> "off"),
    "--watson" => ("search only top strand:", _ -> "on"),
    "--crick" => ("search only bottom strand:", _ -> "on"),
    "-Z" => ("database size is set to:", x -> @sprintf("%.1f Mb", x)),
    "--seed" => ("random number seed", x -> x == 0 ? "one-time arbitrary" : string(x)),
    "--qformat" => ("query format asserted:", identity),
    "--qsingle_seqs" => ("query contains individual seqs:", _ -> "on"),
    "--tformat" => ("target format asserted:", identity),
    "--w_beta" => ("window length beta value:", real_format),
    "--w_length" => ("window length :", identity),
)

function write_flags(io::IO, flags)
    for (flag, (what, show)) in FLAG_SETTINGS
        k = findfirst(==(flag) ∘ first, flags)
        isnothing(k) && continue
        value = last(flags[k])
        (value === nothing || value === false) && continue
        flag == "--seed" && (what *= value == 0 ? ":" : " set to:")
        width = flag in ("--F1", "--F2", "--F3") ? 32 : 35 # as in C
        println(io, padright("# " * what, width), show(value))
    end
end
