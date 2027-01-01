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
    queryfile, seqdb; dna::Bool=false, rna::Bool=false, qformat=nothing, tformat=nothing, qsingle_seqs::Bool=false,
    singlemx::Bool=false, popen=nothing, pextend=nothing, mxfile=nothing, w_beta=nothing, w_length=nothing,
    acc::Bool=false, noali::Bool=false, notextw::Bool=false, textw=nothing, cpu=nothing, options...,
)
    text = text_options(; acc, noali, notextw, textw)
    search_options = (; w_beta, w_length, options...)
    DNAOptions(; search_options...)
    check_standard_input(queryfile, seqdb)
    abc = asserted_alphabet(false, dna, rna)
    queries = read_dna_queries(queryfile; qformat, qsingle_seqs, singlemx, abc)
    made_models = !(queries isa HMMReader)
    scoring = nothing
    function model(query)
        query isa ProfileHMM && return query
        isnucleic(query.abc) || fail("Invalid alphabet type in query for nhmmer. Expect DNA or RNA.")
        if query isa MSA
            name = something(query.name, first(splitext(basename(input_name(queryfile)))))
            return build(query; name, filter(!isnothing ∘ last, pairs((; w_beta, w_length)))...)
        end
        isnothing(scoring) && (scoring = ScoreSystem(query.abc; popen=something(popen, 0.03125), pextend=something(pextend, 0.75), mxfile))
        return build(query, scoring)
    end
    paths = with_output_files(6) do files, io, alignment, tblout, dfamtblout, aliscoresout, hmmout
        write_banner(io, "nhmmer", "search a DNA model, alignment, or sequence against a DNA database")
        write_settings(io, 35, (
            "query file" => input_name(queryfile),
            "target sequence database" => input_name(seqdb),
            "output directed to file" => files[1],
            "MSA of all hits saved to file" => files[2],
            "hits tabular output" => files[3],
            "hits output in Dfam format" => files[4],
            "alignment scores output" => files[5],
            "hmm output" => made_models ? files[6] : nothing,
        ))
        write_text_settings(io, text)
        fraction(x) = isnothing(x) ? nothing : @sprintf("%f", x)
        singlemx && println(io, "# Use score matrix for 1-seq MSAs:  on")
        write_settings(io, 35, ("gap open probability" => fraction(popen), "gap extend probability" => fraction(pextend), "subst score matrix (file)" => mxfile))
        write_dna_settings(io, options)
        write_settings(io, 35, (
            "query format asserted" => qformat,
            "query contains individual seqs" => qsingle_seqs ? "on" : nothing,
            "target format asserted" => tformat,
        ))
        write_window_settings(io, w_beta, w_length)
        write_settings(io, 35, ("number of worker threads" => cpu,))
        print(io, RULE, "\n\n")
        header = true
        threads = something(cpu, Threads.nthreads())
        search_dna(Iterators.map(model, queries), DNATargets(seqdb; format=tformat); threads, search_options...) do result
            made_models && write_hmm(hmmout, result.query)
            write_results(io, result; text...)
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
        outputs = (:o, :A, :tblout, :dfamtblout, :aliscoresout) .=> files[1:5]
        others = (; hmmout=made_models ? files[6] : nothing, acc, noali, notextw, textw, singlemx, popen, pextend, mxfile, dna, rna, qformat, qsingle_seqs, tformat, search_options..., cpu)
        command = command_line("nhmmer", (outputs..., pairs(others)...), input_name(queryfile), input_name(seqdb))
        write_table_tail(tblout, "nhmmer", "SEARCH", input_name(queryfile), input_name(seqdb), command)
    end
    o, A, tblout, dfamtblout, aliscoresout, hmmout = paths
    made_models || rm(hmmout)
    return (; o, A, tblout, dfamtblout, aliscoresout, hmmout=made_models ? hmmout : nothing)
end

"Write the options of [`search_dna`](@ref), those that are not the defaults, to the header of a report."
function write_dna_settings(io::IO, options)
    write_threshold_settings(io, "sequence", options; first_filter="SSV", thresholds=(nothing, DNA_VITERBI_THRESHOLD, DNA_FORWARD_THRESHOLD))
    flag(name, text="on") = isnothing(given(options, name, false)) ? nothing : text
    Z = given(options, :Z)
    write_settings(io, 35, (
        "null2 bias corrections" => flag(:nonull2, "off"),
        "search only top strand" => flag(:watson),
        "search only bottom strand" => flag(:crick),
        "database size is set to" => isnothing(Z) ? nothing : @sprintf("%.1f Mb", Z),
    ))
    write_seed_setting(io, options)
end

write_window_settings(io::IO, w_beta, w_length) = write_settings(io, 35, (
    "window length beta value" => isnothing(w_beta) ? nothing : general_format(w_beta, 6),
    "window length " => w_length,
))
