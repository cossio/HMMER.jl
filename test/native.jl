# The API with Julia objects.

using Printf: @sprintf
using Test: @test, @test_throws, @testset
import HMMER
using HMMER: MSA, Sequence

data(name) = joinpath(@__DIR__, "data", name)
const TINY = MSA(["ACDEFGHIK", "ACDEYGHIK", "ACDEWGHIK"], ["seq1", "seq2", "seq3"]; name = "tiny")
const TARGETS = [Sequence("hit1", "ACDEFGHIK"; desc = "a hit"), Sequence("miss", "TTTTTTTTT"), Sequence("hit2", "ACDEWGHIK")]
hmm_file(hmm) = (path = tempname(); HMMER.write_hmm(path, hmm); path)

@testset "build" begin
    hmm = HMMER.build(TINY)
    @test hmm.name == "tiny"
    @test hmm.M == 9
    @test hmm.abc === HMMER.AMINO
    @test occursin(r"^ACDE.GHIK$"i, String(copy(hmm.consensus)))
    @test all(sum(hmm.match; dims = 1)[2:end] .≈ 1)
    @test isnothing(TINY.abc) # the input is not modified
    @test HMMER.build(TINY; name = "other").name == "other"
    @test HMMER.build(MSA(["ACGT", "ACGT"], ["a", "b"]; name = "n"); abc = HMMER.DNA).abc === HMMER.DNA
    @test_throws HMMER.HMMERError HMMER.build(MSA(["ACD"], ["a"]))
    @test_throws ArgumentError MSA(["ACD", "AC"], ["a", "b"])

    path = tempname()
    HMMER.write_hmm(path, [hmm, HMMER.build(TINY; name = "other")])
    @test [h.name for h in HMMER.HMMReader(path)] == ["tiny", "other"]
    @test maximum(abs, HMMER.fetch_hmm(path, "other").match - hmm.match) < 1.0e-5 # files have 5 decimals
    @test_throws HMMER.HMMERError HMMER.read_hmm(path) # there are two
end

@testset "build from a sequence" begin
    hmm = HMMER.build(Sequence("one", "ACDEFGHIKWX"))
    @test (hmm.name, hmm.M, hmm.abc) == ("one", 11, HMMER.AMINO)
    @test uppercase(String(copy(hmm.consensus))) == "ACDEFGHIKWX"
    @test only(HMMER.search(hmm, [Sequence("a", "ACDEFGHIKW"^2)]; E = 1000)).name == "a"
    dna = HMMER.build(Sequence("one", "ACGTACGTNN"); abc = HMMER.DNA)
    @test dna.abc === HMMER.DNA && dna.max_length >= 10
    @test HMMER.build(Sequence("one", "ACGU", HMMER.RNA)).abc === HMMER.RNA
    gaps = HMMER.build(Sequence("one", "ACDEF"); popen = 0.1, pextend = 0.5)
    @test gaps.transitions[:, 3] ≈ [0.8, 0.1, 0.1, 0.5, 0.5, 0.5, 0.5]
    for bad in ((; popen = 0.5), (; popen = -0.1), (; pextend = 1), (; mx = "PAM30", mxfile = "file"))
        @test_throws ArgumentError HMMER.build(Sequence("one", "ACDEF"); bad...)
    end
    @test_throws HMMER.HMMERError HMMER.build(Sequence("one", ""))
    for bad in ((; mx = "PAM31"), (; mx = "DNA1"), (; mxfile = tempname()))
        @test_throws HMMER.HMMERError HMMER.build(Sequence("one", "ACDEF"); bad...)
    end
end

@testset "score matrix files" begin
    read_matrix(text, abc = HMMER.DNA) = (path = tempname(); write(path, text); HMMER.read_score_matrix(path, abc))
    good = "# comment\n\n  T C G A N # order\nT 4 1 2 3 0\n 1 5 1 1 0\nG 2 1 6 7 0\nA 3 1 7 8 0\nN 0 0 0 0 0\n"
    @test read_matrix(good) == [8 1 7 3; 1 5 1 1; 7 1 6 2; 3 1 2 4]
    @test HMMER.read_score_matrix(data("testsuite/formats.BLOSUM62"), HMMER.AMINO) == HMMER.SCORE_MATRICES["BLOSUM62"]
    for bad in (
            "", "A C G T\n", "A C G\n1 2 3\n1 2 3\n1 2 3\n", "A C G 1\n", "AC G T\n", good * "A 1 2 3 4 5\n",
            replace(good, "7 8 0" => "7 8"), replace(good, "7 8 0" => "7 8 0 1"), replace(good, "8" => "x"),
        )
        @test_throws HMMER.HMMERError read_matrix(bad)
    end
    path = tempname()
    write(path, "A C G T\n" * "-1 -1 -1 -1\n"^4)
    @test_throws HMMER.HMMERError HMMER.ScoreSystem(HMMER.DNA; mxfile = path)
end

@testset "search" begin
    hmm = HMMER.build(TINY)
    result = HMMER.search(hmm, TARGETS; E = 1000, Z = 3)
    @test Set(h.name for h in result) == Set(["hit1", "hit2"])
    @test issorted(result; by = h -> h.evalue)
    hit = result[findfirst(h -> h.name == "hit1", result)]
    @test hit.desc == "a hit"
    @test isnothing(hit.acc)
    @test isnothing(result[findfirst(h -> h.name == "hit2", result)].desc)
    alignment = only(hit.domains).alignment
    @test alignment.sequence == "ACDEFGHIK"
    @test (alignment.seq_from, alignment.seq_to, alignment.hmm_from, alignment.hmm_to) == (1, 9, 1, 9)
    @test occursin("ACDEFGHIK", sprint(show, MIME("text/plain"), alignment))
    @test HMMER.nseq(MSA(HMMER.search(hmm, TARGETS; E = 1000, incE = 1000, incdomE = 1000))) == 2

    @test isempty(HMMER.search(hmm, Sequence[]))
    @test isnothing(MSA(HMMER.search(hmm, [Sequence("a", "")])))
    @test_throws ArgumentError HMMER.search(hmm, TARGETS; E = 0)
    dna = HMMER.build(MSA(["ACGT", "ACGT"], ["a", "b"]; name = "n"); abc = HMMER.DNA)
    @test_throws HMMER.HMMERError HMMER.search([hmm, dna], TARGETS)
    @test_throws HMMER.HMMERError HMMER.search(hmm, [Sequence("bad", "ACD3F")])
    protein = Sequence("protein", HMMER.digitize(HMMER.AMINO, "WYWYW"), HMMER.AMINO)
    @test_throws HMMER.HMMERError HMMER.search(dna, [protein])
    @test_throws HMMER.HMMERError HMMER.align(dna, [protein])
end

@testset "search with sequences" begin
    query = Sequence("query", "MKVLSPADKTNVKAAWGKVGAHAGEYGAEALERM"; desc = "a globin")
    sequences = HMMER.read_sequences(data("globins45.fa"))
    result = HMMER.search(query, sequences)
    @test result isa HMMER.SearchResult{Sequence}
    @test result.query.name == "query"
    @test !isempty(result)
    @test startswith(sprint(HMMER.write_results, result), "Query:       query  [L=34]\nDescription: a globin\n")
    # the same as with the model
    @test [h.score for h in result] == [h.score for h in HMMER.search(HMMER.build(query), sequences)]
    @test length.(HMMER.search([query, query], sequences; threads = 2)) == fill(length(result), 2)
    @test HMMER.search(query, sequences; popen = 0.1, mx = "PAM30")[1].score != result[1].score
    msa = MSA(HMMER.search(query, sequences; incE = 10); with_query = true)
    @test first(msa.names) == "query"
    @test_throws ArgumentError HMMER.search(query, sequences; popen = 1)
end

@testset "iterative search" begin
    query = first(HMMER.read_sequences(data("HBB_HUMAN")))
    rounds = HMMER.search_iteratively(query, data("globins45.fa"))
    @test [r.iteration for r in rounds] == eachindex(rounds)
    @test [r.converged for r in rounds] == [fill(false, length(rounds) - 1); true]
    @test first(rounds).new_targets == first(rounds).targets > 0
    @test last(rounds).new_targets == 0
    @test all(r -> r.hmm.M == length(query), rounds)
    @test first(last(rounds).msa.names) == query.name
    @test occursin("converged", sprint(show, last(rounds)))
    @test length(HMMER.search_iteratively(query, data("globins45.fa"); N = 1)) == 1
    # few targets are included in the first round, if the threshold is strict
    strict = HMMER.search_iteratively(query, data("globins45.fa"); N = 2, incT = 150, weights = :none)
    @test first(strict).targets < first(rounds).targets
    @test_throws ArgumentError HMMER.search_iteratively(query, data("globins45.fa"); N = 0)
    @test_throws ArgumentError HMMER.search_iteratively(query, data("globins45.fa"); incE = 1, incT = 1)
    @test_throws ArgumentError HMMER.search_iteratively(query, data("globins45.fa"); cut_ga = true)
end

@testset "missing accessions and descriptions" begin
    fasta(sq) = sprint(HMMER.write_fasta, sq)
    for sq in (Sequence("a", "ACD"), Sequence("a", "ACD"; acc = "", desc = ""), Sequence(MSA(["A-CD"], ["a"]), 1))
        @test isnothing(sq.acc) && isnothing(sq.desc)
        @test fasta(sq) == ">a\nACD\n"
        @test isnothing(only(HMMER.read_sequences(IOBuffer(fasta(sq)))).desc)
    end
    @test fasta(Sequence("a", "ACD"; acc = "A1")) == ">a A1\nACD\n"
    @test fasta(Sequence("a", "ACD"; desc = "text")) == ">a text\nACD\n"

    hmm = HMMER.build(TINY)
    msa = HMMER.align(hmm, [Sequence("a", "ACDEFGHIK"; acc = "A1"), Sequence("b", "ACDEFGHIK")])
    @test isequal(msa.sqacc, ["A1", nothing]) && isnothing(msa.sqdesc)
    hit = only(HMMER.scan(Sequence("a", "ACDEFGHIK"), [hmm]; E = 1000))
    @test isnothing(hit.acc) && isnothing(hit.desc)
end

@testset "scan" begin
    hmms = [HMMER.build(HMMER.read_msa(data("$name.sto")); name) for name in ("globins4", "fn3")]
    hmms[1].acc = "ACC1"
    path = hmm_file(hmms)
    sequences = [first(HMMER.read_sequences(data("7LESS_DROME"))); first(HMMER.read_sequences(data("globins45.fa"))); Sequence("empty", "")]
    fields(result) = [(hit.name, hit.acc, hit.evalue, hit.score, [(d.score, d.alignment.sequence) for d in hit.domains]) for hit in result]
    results = HMMER.scan(sequences, hmms; threads = 2)
    @test [[hit.name for hit in result] for result in results] == [["fn3"], ["globins4"], []]
    @test fields(HMMER.scan(sequences[1], hmms)) == fields(results[1])
    # the same score as in a search
    @test only(results[2]).score == only(HMMER.search(hmms[1], sequences[2:2])).score
    @test only(results[2]).evalue ≈ 2 * only(HMMER.search(hmms[1], sequences[2:2])).evalue

    @test HMMER.scan(sequences[1:0], hmms) == []
    @test_throws HMMER.HMMERError HMMER.scan(sequences, HMMER.ProfileHMM[])
    @test_throws HMMER.HMMERError HMMER.scan(Sequence("bad", "ACD3F"), hmms)

    # from files
    saved = HMMER.read_hmms(path)
    expected = fields.(HMMER.scan(sequences, saved))
    @test fields.(HMMER.scan(sequences, path)) == expected
    @test_throws r"use hmmpress first" HMMER.hmmscan(path, data("globins45.fa"))
    pressed = HMMER.hmmpress(path)
    @test fields.(HMMER.scan(sequences, path)) == expected
    @test length(HMMER.scan(data("globins45.fa"), path)) == 45

    # the binary file and its index
    @test [hmm.match for hmm in HMMER.read_hmms(pressed.h3m)] == [hmm.match for hmm in saved]
    index = HMMER.SSIIndex(pressed.h3i)
    second = HMMER.find_record(index, "fn3")
    @test (second.name, second.length) == ("fn3", 0)
    @test read(pressed.h3m)[(second.offset + 1):(second.offset + 4)] == read(pressed.h3m, 4)
    @test HMMER.find_record(index, "ACC1").name == "globins4"
    @test isnothing(HMMER.find_record(index, "other"))

    # wrong files
    bytes = read(pressed.h3f)
    write(pressed.h3f, [0xf3, 0xe6, 0xe5, 0xb3], bytes[5:end])
    @test_throws r"outdated" HMMER.scan(sequences, path)
    write(pressed.h3f, bytes[1:(end - 100)])
    @test_throws HMMER.HMMERError HMMER.scan(sequences, path)
    write(pressed.h3f, "something else")
    @test_throws r"bad magic" HMMER.scan(sequences, path)
    write(pressed.h3m, read(pressed.h3m)[1:(end - 100)])
    @test_throws HMMER.HMMERError HMMER.read_hmms(pressed.h3m)
end

@testset "search with a reader of sequences" begin
    hmm = HMMER.build(HMMER.read_msa(data("globins4.sto")); name = "globins4")
    scores(result) = [(hit.name, hit.score) for hit in result]
    fasta, stockholm = data("globins45.fa"), tempname()
    write(stockholm, read(HMMER.hmmalign(hmm_file(hmm), fasta).o))
    expected = scores(HMMER.search(hmm, fasta))
    @test length(expected) == 45
    for path in (fasta, stockholm), abc in (nothing, HMMER.AMINO)
        @test scores(HMMER.search(hmm, HMMER.SequenceReader(path; abc))) == expected
    end
    @test_throws HMMER.HMMERError HMMER.search(hmm, HMMER.SequenceReader(data("MADE1.sto"); abc = HMMER.DNA))
end

@testset "numbers in reports" begin
    # these have their own code for speed; compare them with Printf
    for e in -289:7:289, m in (1.0, 1.05, 2.5, 3.14159, 9.4999, 9.5, 9.95, 9.96)
        x = m * exp10(e)
        @test HMMER.general_format(x, 2) == HMMER.exact_format(x, 2)
    end
    for x in (0.0, 0.25, 0.125, 9.5e-5, 0.0001, 0.099, 0.0995, 1.0, 9.95, 10.5, 99.5, 100.0, Inf)
        @test HMMER.general_format(x, 2) == HMMER.exact_format(x, 2)
    end
    for x in (0.0f0, -0.0f0, -0.04f0, 0.05f0, 0.25f0, 0.35f0, 9.96f0, -12.34f0, 99.95f0, 123456.7f0, 3.0f12, Inf32, -Inf32, NaN32, 0.15, 2.45)
        @test HMMER.fixed(x, 1, 6) == @sprintf("%6.1f", x)
        @test HMMER.fixed(x, 2, 4) == @sprintf("%4.2f", x)
    end
end

@testset "overlapping envelopes" begin
    # two parts of the model align to almost the same residues, next to another domain
    domains = [(1, 50, 1, 50), (51, 100, 1, 50), (53, 102, 100, 149)] # residues, nodes
    segments = [HMMER.Segment(sample, domain...) for sample in 1:200 for domain in domains]
    @test HMMER.significant_envelopes(segments, 200) == [(1, 50), (53, 102)]
end

@testset "model without consensus" begin
    hmm = HMMER.build(TINY)
    expected = HMMER.search(hmm, TARGETS)
    @test !isempty(expected)
    consensus, hmm.consensus = hmm.consensus, nothing
    hmm = HMMER.read_hmm(hmm_file(hmm))
    @test isnothing(hmm.consensus)
    @test sprint(HMMER.write_domain_table, HMMER.search(hmm, TARGETS)) == sprint(HMMER.write_domain_table, expected)
    @test isnothing(hmm.consensus)
end

@testset "tiny probabilities in HMM files" begin
    hmm = HMMER.build(TINY)
    hmm.match[2:4, 3] .= (1.0f-44, 1.0f-40, 0)
    again = HMMER.read_hmm(hmm_file(hmm))
    @test again.match ≈ hmm.match atol = 1.0e-4
    @test again.match[2:4, 3] ≈ hmm.match[2:4, 3] rtol = 0.1
end

@testset "threads" begin
    hmms = [HMMER.build(HMMER.read_msa(data("$name.sto")); name) for name in ("globins4", "fn3")]
    # enough sequences for several blocks
    sequences = repeat(HMMER.read_sequences(data("globins45.fa")), 60)
    sequences = [Sequence("$(sq.name)-$i", sq.residues) for (i, sq) in enumerate(sequences)]
    fasta = tempname()
    open(io -> foreach(sq -> HMMER.write_fasta(io, sq), sequences), fasta, "w")
    text(results) = sprint(io -> foreach(r -> HMMER.write_domain_table(io, r), results))
    expected = text(HMMER.search(hmms, sequences; threads = 1))
    @test count('\n', expected) > 2700
    @test text(HMMER.search(hmms, sequences; threads = 4)) == expected
    @test text(HMMER.search(hmms, fasta; threads = 4)) == expected
    write(fasta, read(fasta, String) * ">bad\nAC3\n")
    @test_throws HMMER.HMMERError HMMER.search(hmms, fasta; threads = 4)
end

@testset "align" begin
    hmm = HMMER.build(TINY)
    msa = HMMER.align(hmm, [Sequence("a", "ACDEFGHIK"), Sequence("b", "ACDEGHIKWW"), Sequence("empty", "")])
    @test msa.names == ["a", "b", "empty"]
    @test length(unique(length.(msa.rows))) == 1
    @test filter(c -> isletter(Char(c)), msa.rows[2]) == b"ACDEGHIKww"
    @test_throws HMMER.HMMERError HMMER.align(hmm, Sequence[])
end

@testset "align together with the alignment that the model was built from" begin
    msa = HMMER.read_msa(data("globins4.sto"))
    hmm = HMMER.build(msa; name = "globins4")
    sequence = Sequence("a", "WW" * String(HMMER.consensus(hmm)))
    aligned = HMMER.align(hmm, [sequence]; mapali = msa)
    @test aligned.names == [msa.names; "a"]
    @test HMMER.align(hmm, [sequence]; mapali = data("globins4.sto")).rows == aligned.rows
    @test count(c -> isletter(Char(c)), only(HMMER.align(hmm, [sequence]).rows)) == hmm.M + 2
    @test count(c -> isletter(Char(c)), only(HMMER.align(hmm, [sequence]; trim = true).rows)) == hmm.M
    @test_throws HMMER.HMMERError HMMER.align(hmm, [sequence]; mapali = TINY)
end

@testset "sequences from a model" begin
    hmm = HMMER.build(HMMER.read_msa(data("fn3.sto")); name = "fn3")
    sequences = HMMER.emit(hmm, 20; seed = 1)
    @test first(sequences).name == "fn3-sample1"
    @test String.(sequences) == String.(HMMER.emit(hmm, 20; seed = 1))
    @test length(HMMER.search(hmm, sequences)) == 20
    mean_length(mode; L) = sum(length, HMMER.emit(hmm, 100; seed = 1, profile = true, mode, L)) / 100
    @test mean_length(:uniglocal; L = 1000) > 800 + mean_length(:uniglocal; L = 0)
    @test_throws ArgumentError HMMER.emit(hmm; profile = true, mode = :other)
    msa = HMMER.emit_alignment(hmm, 5; seed = 1)
    @test [uppercase(filter(isletter, String(copy(row)))) for row in msa.rows] == uppercase.(String.(sequences[1:5]))
    @test String(HMMER.consensus(HMMER.build(TINY); minl = 0.5, minu = 1.0)) == "acdexghik"
end

@testset "statistics and logo" begin
    hmm = HMMER.build(HMMER.read_msa(data("fn3.sto")); name = "fn3")
    logo = HMMER.logo(hmm)
    @test size(logo.heights) == (20, hmm.M)
    @test vec(sum(logo.heights; dims = 1)) ≈ logo.relent rtol = 1.0e-4
    @test HMMER.model_statistics(hmm).relent ≈ sum(logo.relent) / hmm.M rtol = 1.0e-4
    @test minimum(HMMER.logo(hmm; height = :score).heights) < 0
    @test_throws ArgumentError HMMER.logo(hmm; height = :other)
end

@testset "simulated scores" begin
    hmm = HMMER.build(HMMER.read_msa(data("fn3.sto")); name = "fn3")
    for algorithm in (:viterbi, :forward, :msv)
        scores(; kws...) = HMMER.simulate_scores(hmm; n = 50, algorithm, seed = 1, kws...)
        exact = scores()
        @test scores(; threads = 1) == exact
        # the filters take the cost of the residues that aren't aligned as 3 nats
        @test maximum(abs, scores(; fast = true) - exact) < (algorithm === :forward ? 0.01 : 3 / log(2))
        @test all(scores(; mode = :uniglocal) .< 0) || algorithm === :msv
    end
    @test all(HMMER.simulate_scores(hmm; n = 50, seed = 1) .<= HMMER.simulate_scores(hmm; n = 50, seed = 1, algorithm = :forward, EfL = 200)) # the same sequences
    @test_throws ArgumentError HMMER.simulate_scores(hmm; algorithm = :other)
    @test_throws ArgumentError HMMER.simulate_scores(hmm; algorithm = :hybrid, fast = true)
end

@testset "mask" begin
    msa = MSA(["AC-DEFGHIK", "ACWDEYGHIK", "AC-DEWGHIK"], ["a", "b", "c"]; name = "masked")
    @test HMMER.match_columns(msa) == [1:2; 4:10]
    masked(ranges; kws...) = String(copy(HMMER.mask(msa, ranges; kws...).mm))
    @test masked([2:5]) == ".mmmm....."
    @test masked([2:5, 10:10]; model = true, symfrac = 0.1) == ".mmmm....m"
    @test masked([3:4]; model = true) == "...mm....."
    @test String(copy(HMMER.mask(HMMER.mask(msa, [1:1]), [3:3]; append = true).mm)) == "m.m......."
    @test isnothing(msa.mm)
    hmm = HMMER.build(HMMER.mask(msa, [1:3]))
    @test hmm.match[:, 2] ≈ HMMER.Background(hmm.abc).f atol = 1.0e-3
    @test_throws HMMER.HMMERError HMMER.mask(msa, [5:11])
end

@testset "saturated arithmetic" begin
    # from the tests of SIMD
    v = HMMER.Vec{4, UInt8}((150, 250, 125, 0))
    @test HMMER.add_saturate(v, typeof(v)(50)) === typeof(v)((200, 255, 175, 50))
    @test HMMER.sub_saturate(v, typeof(v)(100)) === typeof(v)((50, 150, 25, 0))
    v = HMMER.Vec{4, Int8}((100, -100, 20, -20))
    @test HMMER.add_saturate(v, typeof(v)(50)) === typeof(v)((127, -50, 70, 30))
    @test HMMER.sub_saturate(v, typeof(v)(50)) === typeof(v)((50, -128, -30, -70))

    # against scalar arithmetic: all pairs of bytes, and a sample of words
    for V in (HMMER.VecB, HMMER.VecS, HMMER.VecW)
        T = eltype(V)
        values = T == Int16 ? [typemin(T):Int16(997):typemax(T); Int16[-1, 0, 1, typemax(T)]] : typemin(T):typemax(T)
        limited(x) = V(clamp(x, T))
        @test all(HMMER.add_saturate(V(a), V(b)) === limited(Int(a) + Int(b)) for a in values, b in values)
        @test all(HMMER.sub_saturate(V(a), V(b)) === limited(Int(a) - Int(b)) for a in values, b in values)
    end
end
