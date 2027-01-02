# The programs to search DNA.

startswith_hmm(data::Vector{UInt8}) =
    length(data) > 5 && (view(data, 1:5) == codeunits("HMMER") || all(>=(0x80), view(data, 1:4))) # the latter in binary formats

"The model, alignment or sequence of each query in a file, as [`nhmmer`](@ref) tells them apart."
function read_dna_queries(input::Input; qformat = nothing, qsingle_seqs::Bool = false, singlemx::Bool = false, abc::Union{Alphabet, Nothing} = nothing)
    path = input_name(input)
    data = input isa IO ? maybe_gunzip(read(input)) : read_file(input)
    read_alignments(format) = collect(MSA, MSAReader(copy(data), path; format, abc = something(abc, :guess)))
    read_sequences(format) = collect(Sequence, SequenceReader(copy(data), path; format, abc = something(abc, :guess)))
    queries = if !isnothing(qformat)
        format = known_format(ALL_FORMATS, qformat, "input sequence file")
        haskey(MSA_FORMATS, format) && !qsingle_seqs ? read_alignments(format) : read_sequences(format)
    elseif startswith_hmm(data)
        qsingle_seqs && fail("--qsingle_seqs flag is incompatible with an hmm-formatted query file")
        HMMReader(data, path)
    else
        msas = qsingle_seqs ? nothing : try
                reader = MSAReader(copy(data), path; abc = something(abc, :guess))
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
- `popen`, `pextend`, `mxfile`: gap open and extend probabilities, 0.03125 and 0.75 by default,
  and file with a score matrix, to make models from single sequences
- `w_beta`, `w_length`: see [`search_dna`](@ref)

What to report:
- `E=10`, `T`, `incE=0.01`, `incT`, `cut_ga`, `cut_nc`, `cut_tc`, `Z`: see [`search_dna`](@ref)
- `acc`: show accessions instead of names
- `noali`: leave alignments out of the main report
- `textw`: width of the main report, 120 by default, which is the minimum; with `notextw` it has
  no limit, and `A` is in Pfam format

How to search:
- `max`, `F1=0.02`, `F2=3e-3`, `F3=3e-5`, `nobias`, `nonull2`, `seed=42`, `watson`, `crick`: see
  [`search_dna`](@ref)
- `cpu`: number of threads to use; by default, all the threads of the Julia session

To get the hits as Julia objects, see [`search_dna`](@ref).
"""
function nhmmer(
        queryfile, seqdb; dna::Bool = false, rna::Bool = false, qformat = nothing, tformat = nothing, qsingle_seqs::Bool = false,
        singlemx::Bool = false, popen = nothing, pextend = nothing, mxfile = nothing, w_beta = nothing, w_length = nothing,
        acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing, cpu = nothing, options...,
    )
    text = text_options(; acc, noali, notextw, textw)
    search_options = (; w_beta, w_length, options...)
    DNAOptions(; search_options...) # throws if they are not valid
    check_standard_input(queryfile, seqdb)
    abc = asserted_alphabet(false, dna, rna)
    queries = read_dna_queries(queryfile; qformat, qsingle_seqs, singlemx, abc)
    made_models = !(queries isa HMMReader)
    targets = dna_targets(seqdb; format = tformat)
    scoring = nothing
    function model(query)
        query isa ProfileHMM && return query
        query_abc = query.abc::Alphabet
        isnucleic(query_abc) || fail("Invalid alphabet type in query for nhmmer. Expect DNA or RNA.")
        if query isa MSA
            name = something(query.name, first(splitext(basename(input_name(queryfile)))))
            return build(query; name, filter(!isnothing ∘ last, pairs((; w_beta, w_length)))...)
        end
        isnothing(scoring) && (scoring = ScoreSystem(query_abc; popen = something(popen, 0.03125), pextend = something(pextend, 0.75), mxfile))
        return build(query, scoring)
    end
    query_name, target_name = input_name(queryfile), input_name(seqdb)
    paths = with_output_files(:o, :A, :tblout, :dfamtblout, :aliscoresout, :hmmout) do files, paths
        io = files.o
        write_banner(io, "nhmmer", "search a DNA model, alignment, or sequence against a DNA database")
        write_settings(
            io, 35, (
                "query file" => query_name,
                "target sequence database" => target_name,
                "output directed to file" => paths.o,
                "MSA of all hits saved to file" => paths.A,
                "hits tabular output" => paths.tblout,
                "hits output in Dfam format" => paths.dfamtblout,
                "alignment scores output" => paths.aliscoresout,
                "hmm output" => made_models ? paths.hmmout : nothing,
            )
        )
        write_text_settings(io, text)
        singlemx && println(io, "# Use score matrix for 1-seq MSAs:  on")
        write_settings(
            io, 35, (
                "gap open probability" => maybe(six_decimals, popen),
                "gap extend probability" => maybe(six_decimals, pextend),
                "subst score matrix (file)" => mxfile,
            )
        )
        write_threshold_settings(io, "sequence", options; first_filter = "SSV", thresholds = (nothing, DNA_THRESHOLDS[2:3]...))
        write_settings(io, 35, ("input query is asserted as" => asserted_name(abc),))
        write_dna_settings(io, options, "database size is set to" => maybe(x -> @sprintf("%.1f Mb", x), given(options, :Z)))
        write_settings(
            io, 35, (
                "query format asserted" => qformat,
                "query contains individual seqs" => qsingle_seqs ? "on" : nothing,
                "target format asserted" => tformat,
            )
        )
        write_window_settings(io, w_beta, w_length)
        write_settings(io, 35, ("number of worker threads" => cpu,))
        print(io, RULE, "\n\n")
        results = function (f)
            return search_dna(Iterators.map(model, queries), targets; threads = thread_count(cpu), search_options...) do result
                made_models && write_hmm(files.hmmout, result.query)
                write_alignment_scores(files.aliscoresout, result)
                f(result)
            end
        end
        write_reports(results, files, paths, text)
        outputs = merge(paths, (; hmmout = made_models ? paths.hmmout : nothing))
        others = (; acc, noali, notextw, textw, singlemx, popen, pextend, mxfile, dna, rna, qformat, qsingle_seqs, tformat)
        finish_reports(files, "nhmmer", query_name, target_name, outputs, others, search_options, (; cpu))
    end
    made_models && return paths
    rm(paths.hmmout)
    return merge(paths, (; hmmout = nothing))
end

"""
    nhmmscan(hmmdb, seqfile; options...)

Search the nucleic profile HMMs in `hmmdb`, which [`hmmpress`](@ref) must have prepared, for those
that match each of the nucleic sequences in `seqfile`, on both strands.

Returns a named tuple with the paths of the output files:
- `o`: the main report, with alignments
- `tblout`: table of hits
- `dfamtblout`: table of hits, in the format of Dfam
- `aliscoresout`: score of each position of each alignment. The manual of HMMER 3.4 has this
  option, but the program does not.

Keyword arguments mirror the command-line options of the `nhmmscan` program:
- `E=10`, `T`, `incE=0.01`, `incT`, `cut_ga`, `cut_nc`, `cut_tc`, `max`, `F1=0.02`, `F2=3e-3`,
  `F3=3e-5`, `nobias`, `nonull2`, `seed=42`, `watson`, `crick`: see [`scan_dna`](@ref)
- `acc`, `noali`, `textw=120`, `notextw`: format of the main report, as in [`nhmmer`](@ref)
- `qformat`: format of `seqfile`; by default it is detected
- `cpu`: number of threads to use; by default, all the threads of the Julia session
- `Z`, `w_beta`, `w_length`: taken, but without any effect, as in HMMER 3.4

To get the hits as Julia objects, see [`scan_dna`](@ref).
"""
function nhmmscan(
        hmmdb, seqfile; qformat = nothing, w_beta = nothing, w_length = nothing, Z = nothing,
        acc::Bool = false, noali::Bool = false, notextw::Bool = false, textw = nothing, cpu = nothing, options...,
    )
    text = text_options(; acc, noali, notextw, textw)
    DNAOptions(; Z, w_beta, w_length, options...) # throws if they are not valid
    isfile(hmmdb) || fail("HMM file ", hmmdb, " not found")
    db = open_dna_models(PressedDatabase(hmmdb), 1)
    search_options = DNAOptions(true; options...)
    sequences = SequenceReader(seqfile; format = qformat, db.abc)
    query = input_name(seqfile)
    return with_output_files(:o, :tblout, :dfamtblout, :aliscoresout) do files, paths
        io = files.o
        write_banner(io, "nhmmscan", "search DNA sequence(s) against a DNA profile database")
        write_settings(
            io, 35, (
                "query sequence file" => query,
                "target HMM database" => hmmdb,
                "output directed to file" => paths.o,
                "per-seq hits tabular output" => paths.tblout,
                "hits output in Dfam format" => paths.dfamtblout,
                "alignment scores output" => paths.aliscoresout,
            )
        )
        write_text_settings(io, text)
        write_threshold_settings(io, "profile", options; thresholds = DNA_THRESHOLDS)
        write_dna_settings(io, options, "sequence search space set to" => maybe(x -> @sprintf("%.0f", x), Z))
        write_settings(io, 35, ("input seqfile format asserted" => qformat,))
        write_window_settings(io, w_beta, w_length)
        write_settings(io, 35, ("multithread parallelization" => worker_setting(cpu),))
        print(io, RULE, "\n\n")
        results = function (f)
            return scan_dna(sequences, db, search_options, thread_count(cpu)) do result
                write_alignment_scores(files.aliscoresout, result, db)
                f(result)
            end
        end
        write_reports(results, files, paths, text)
        finish_reports(files, "nhmmscan", query, hmmdb, paths, (; acc, noali, notextw, textw), options, (; Z, qformat, w_beta, w_length, cpu))
    end
end

"Settings of a search of DNA, after its thresholds. `size` describes the option `Z`."
function write_dna_settings(io::IO, options, size::Pair)
    write_settings(
        io, 35, (
            "null2 bias corrections" => flag(options, :nonull2, "off"),
            "search only top strand" => flag(options, :watson),
            "search only bottom strand" => flag(options, :crick),
            size,
        )
    )
    return write_seed_setting(io, options)
end

write_window_settings(io::IO, w_beta, w_length) = write_settings(
    io, 35, (
        "window length beta value" => maybe(x -> general_format(x, 6), w_beta),
        "window length " => w_length,
    )
)
