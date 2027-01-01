using Test: @test, @testset
using HMMER: esl_reformat
using Main.HMMERTestFixtures: fasta_sequences, write_test_alignment

@testset "esl_reformat" begin
    stk_file = write_test_alignment()
    out = esl_reformat("afa", stk_file; informat = "stockholm")
    @test keys(out) == (:o,)
    @test fasta_sequences(out.o) == Dict(
        "seq1" => "ACDEFGHIK",
        "seq2" => "ACDEYGHIK",
        "seq3" => "ACDEWGHIK",
    )
end
