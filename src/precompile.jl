# Compile the main functions when the package is installed, so that first calls are fast.

@setup_workload begin
    rows = ["MKVLSPADKTNVKAAWGKVGAHAGEYGAEALERM", "MKHLTPEEKSAVTALWGKV--NVDEVGGEALGRL", "MKVLSEGEWQLVLHVWAKVEADVAGHGQDILIRL"]
    @compile_workload begin
        mktempdir() do dir
            msa = MSA(rows, ["a", "b", "c"]; name="precompile")
            msafile, fasta = joinpath(dir, "msa.sto"), joinpath(dir, "sequences.fa")
            write_msa(msafile, msa, "stockholm")
            open(fasta, "w") do io
                foreach(i -> write_fasta(io, Sequence(msa, i)), 1:3)
                write_fasta(io, Sequence("d", replace(join(rows), '-' => "")^2))
            end
            built = hmmbuild(msafile)
            pressed = hmmpress(built.hmmout)
            outputs = [
                values(pressed)..., values(hmmscan(built.hmmout, fasta))...,
                values(built)..., values(hmmsearch(built.hmmout, fasta))..., hmmfetch(built.hmmout, "precompile").o,
                hmmalign(built.hmmout, fasta).o, esl_reformat("afa", msafile).o, esl_reformat("fasta", msafile).o,
            ]
            foreach(rm, outputs)

            dna = "TTAGGTTGGTGCAAAAGTAATTGCGGTTTTTGCCATTACTTTTAATGGCAAAAACCGCAATTACTTTTGCACCAACCTAA"
            query, genome = joinpath(dir, "query.fa"), joinpath(dir, "genome.fa")
            write(query, ">query\n", dna, "\n")
            write(genome, ">genome\n", "GATTACACCTGA"^20, dna, "GATTACACCTGA"^20, "\n")
            found = nhmmer(query, genome)
            database = makehmmerdb(genome).binaryfile
            pressed = hmmpress(found.hmmout)
            outputs = [
                values(pressed)..., values(nhmmscan(found.hmmout, genome))...,
                values(nhmmer(found.hmmout, database))..., values(found)..., database,
            ]
            foreach(rm, filter(!isnothing, outputs))
            hmm = build(read_msa(msafile))
            search(hmm, [Sequence("a", "MKVLSPADKTNVKAAWGKVGAHAGEYGAEALERM")])
        end
    end
end
