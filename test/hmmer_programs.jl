using Test: @test, @test_throws, @testset
using HMMER: HMMERError, hmmalign, hmmbuild, hmmfetch, hmmsearch
using Main.HMMERTestFixtures: normalized_alignment_sequences, write_test_alignment, write_test_fasta

build_test_hmm() = hmmbuild(write_test_alignment(); n = "tiny", amino = true)

@testset "hmmbuild" begin
    build = build_test_hmm()
    @test keys(build) == (:hmmout, :o, :O)
    @test all(isfile, build)

    summary = read(build.o, String)
    @test occursin("name (the single) HMM:            tiny", summary)
    @test occursin("input alignment is asserted as:   protein", summary)

    @test_throws ArgumentError hmmbuild(write_test_alignment(); amino = true, dna = true)
    @test_throws HMMERError hmmbuild(tempname())
end

@testset "hmmsearch" begin
    build = build_test_hmm()
    seqdb = write_test_fasta()
    search = hmmsearch(build.hmmout, seqdb; Z = 3, E = 1000.0, cpu = 1)
    @test keys(search) == (:o, :A, :tblout, :domtblout, :pfamtblout)
    @test all(isfile, search)

    tblout = read(search.tblout, String)
    @test occursin("hit1", tblout)
    @test occursin("hit2", tblout)
    @test !occursin("miss", tblout)
    @test occursin("-E 1000.0", tblout)
    @test occursin("-Z 3", tblout)
    @test occursin("--cpu 1", tblout)

    @test_throws HMMERError hmmsearch(tempname(), seqdb)
    @test_throws HMMERError hmmsearch(build.hmmout, tempname())
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; E = -1)
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; E = 1, T = 10)
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; domT = 10, cut_ga = true)
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; max = true, F1 = 0.1)
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; textw = 80)
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; textw = 150, notextw = true)
    @test_throws ArgumentError hmmsearch(build.hmmout, seqdb; seed = -1)
    @test_throws HMMERError hmmsearch(build.hmmout, seqdb; cut_ga = true) # the model has no thresholds
end

@testset "hmmfetch" begin
    build = build_test_hmm()
    fetch = hmmfetch(build.hmmout, "tiny")
    @test keys(fetch) == (:o,)
    @test read(fetch.o) == read(build.hmmout)
    @test_throws HMMERError hmmfetch(build.hmmout, "other")
end

@testset "hmmalign" begin
    build = build_test_hmm()
    seqdb = write_test_fasta()
    aln = hmmalign(build.hmmout, seqdb; informat = "fasta", outformat = "afa")
    @test keys(aln) == (:o,)

    aligned_sequences = normalized_alignment_sequences(aln.o)
    @test aligned_sequences["hit1"] == "ACDEFGHIK"
    @test aligned_sequences["hit2"] == "ACDEWGHIK"
    @test aligned_sequences["miss"] == "T"

    @test_throws HMMERError hmmalign(build.hmmout, seqdb; outformat = "nonsense")
end
