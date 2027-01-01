# HMMER's `testsuite/`, for the programs that search DNA: the exercises of `testsuite.sqc`, and
# the integration tests i18, iss159, and the parts of i17 and i21 about nhmmer.
#
# Not here: i20 and the exercises of makehmmerdb. It is not ported, because nhmmer is about as
# fast without the databases that it makes, and these miss some hits.

using Test: @test, @test_throws, @testset
import HMMER
using HMMER: HMMERError, Sequence, hmmbuild, hmmpress, nhmmer, nhmmscan, scan_dna, search_dna
using Main.HMMERSampling: random_residues, text_sequence

data(name) = joinpath(@__DIR__, "data", "testsuite", name)
const MADE1 = hmmbuild(joinpath(@__DIR__, "data", "MADE1.sto")).hmmout
const DNA = HMMER.DNA

function write_file(text)
    path = tempname()
    write(path, text)
    return path
end
write_sequences(sequences) = write_file(sprint(io -> foreach(sq -> HMMER.write_fasta(io, sq), sequences)))
contents(path) = read(path, String)
rows(path) = [split(line; limit = 16) for line in eachline(path) if !startswith(line, '#')]
reverse_complement(s::String) = map(c -> Dict('A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A')[c], reverse(s))
random_dna(rng, L) = String(text_sequence("random", DNA, random_residues(rng, DNA, L)))

# the consensus of MADE1 in two random sequences, once in each strand
const CONSENSUS = uppercase(filter(isletter, String(HMMER.read_hmm(MADE1).consensus)))
const TARGETS = let rng = HMMER.MersenneRNG(42)
    random(L) = random_dna(rng, L)
    [Sequence("first", random(300) * CONSENSUS * random(500)), Sequence("second", random(700) * reverse_complement(CONSENSUS) * random(20))]
end
const TARGET_FILE = write_sequences(TARGETS)

@testset "exercise nhmmer" begin
    result = nhmmer(MADE1, TARGET_FILE)
    o = contents(result.o)
    @test endswith(o, "[ok]\n")
    found = rows(result.tblout)
    @test [r[1] for r in found if r[12] == "+"][1] == "first" && [r[1] for r in found if r[12] == "-"][1] == "second"
    without_times(path) = filter(!startswith("# "), readlines(path))
    @test without_times(nhmmer(MADE1, TARGET_FILE; seed = 42).o) == without_times(result.o)
    @test startswith(contents(result.A), "# STOCKHOLM 1.0")
    @test length(rows(result.dfamtblout)) == length(found)
    @test occursin("\n  $(HMMER.read_hmm(MADE1).acc)   1 ttagg", contents(nhmmer(MADE1, TARGET_FILE; acc = true).o))
    @test !occursin("\n  Alignment:", contents(nhmmer(MADE1, TARGET_FILE; noali = true).o))
    @test occursin(r"max ASCII text line length: +256", contents(nhmmer(MADE1, TARGET_FILE; textw = 256).o))
    for options in (
            (; E = 0.01), (; T = 20), (; incE = 0.01), (; incT = 20), (; max = true), (; F1 = 0.03), (; F2 = 0.002), (; F3 = 0.0002),
            (; nobias = true), (; nonull2 = true), (; Z = 45_000_000), (; notextw = true),
        )
        @test length(rows(nhmmer(MADE1, TARGET_FILE; options...).tblout)) >= 2
    end
    watson, crick = rows(nhmmer(MADE1, TARGET_FILE; watson = true).tblout), rows(nhmmer(MADE1, TARGET_FILE; crick = true).tblout)
    @test all(r -> r[12] == "+", watson) && all(r -> r[12] == "-", crick)
    @test length(watson) + length(crick) == length(found)
    # incompatible options, models of proteins, and formats that are not supported
    @test_throws ArgumentError nhmmer(MADE1, TARGET_FILE; watson = true, crick = true)
    @test_throws ArgumentError nhmmer(MADE1, TARGET_FILE; E = 1, T = 1)
    @test_throws HMMERError nhmmer(data("20aa.hmm"), TARGET_FILE)
    @test_throws HMMERError nhmmer(MADE1, TARGET_FILE; tformat = "fmindex") # a database of makehmmerdb
end

@testset "exercise nhmmscan" begin
    database = write_file(contents(MADE1) * contents(data("3box.hmm")))
    @test_throws HMMERError nhmmscan(database, TARGET_FILE) # not pressed
    hmmpress(database)
    result = nhmmscan(database, TARGET_FILE)
    @test endswith(contents(result.o), "[ok]\n")
    found = rows(result.tblout)
    @test Set((r[1], r[3]) for r in found) ⊇ [("MADE1", "first"), ("MADE1", "second")]
    @test length(rows(result.dfamtblout)) == length(rows(result.aliscoresout)) == length(found)
    @test occursin("\n  $(HMMER.read_hmm(MADE1).acc)   1 ttagg", contents(nhmmscan(database, TARGET_FILE; acc = true).o))
    @test !occursin("\n  Alignment:", contents(nhmmscan(database, TARGET_FILE; noali = true).o))
    @test occursin(r"max ASCII text line length: +256", contents(nhmmscan(database, TARGET_FILE; textw = 256).o))
    without_times(path) = filter(!startswith("# "), readlines(path))
    @test without_times(nhmmscan(database, TARGET_FILE; seed = 42).o) == without_times(result.o)
    for options in (
            (; E = 0.01), (; T = 20), (; incE = 0.01), (; incT = 20), (; max = true), (; F1 = 0.03), (; F2 = 0.002), (; F3 = 0.0002),
            (; nobias = true), (; nonull2 = true), (; Z = 45_000_000), (; notextw = true), (; qformat = "fasta"),
        )
        @test count(r -> r[1] == "MADE1", rows(nhmmscan(database, TARGET_FILE; options...).tblout)) >= 2
    end
    watson, crick = rows(nhmmscan(database, TARGET_FILE; watson = true).tblout), rows(nhmmscan(database, TARGET_FILE; crick = true).tblout)
    @test all(r -> r[12] == "+", watson) && all(r -> r[12] == "-", crick)
    @test count(r -> r[1] == "MADE1", [watson; crick]) == count(r -> r[1] == "MADE1", found)
    @test_throws ArgumentError nhmmscan(database, TARGET_FILE; watson = true, crick = true)
    @test_throws ArgumentError nhmmscan(database, TARGET_FILE; max = true, F1 = 0.1)

    # nhmmscan finds what nhmmer does
    summary(h, hmm, sq) = (hmm, sq, h.score, h.bias, h.domains[1].env_from, h.domains[1].env_to)
    hmms = HMMER.read_hmms(database)
    searched = [summary(h, r.query.name, h.name) for r in search_dna(hmms, TARGETS; E = 1000) for h in r]
    for db in (database, hmms), threads in (1, 4)
        scanned = [summary(h, h.name, r.query.name) for r in scan_dna(TARGETS, db; E = 1000, threads) for h in r]
        @test issubset(searched, scanned) || issubset(scanned, searched) # E-values are different
    end
    @test_throws ArgumentError scan_dna(TARGETS, hmms; Z = 10)
    @test_throws HMMERError scan_dna(TARGETS, [HMMER.read_hmm(data("20aa.hmm"))])
end

@testset "i17: standard input" begin
    with_stdin(f, path) = open(io -> redirect_stdin(f, io), path)
    without_comments(path) = filter(!startswith('#'), readlines(path))
    expected = without_comments(nhmmer(MADE1, TARGET_FILE).o)
    @test without_comments(with_stdin(() -> nhmmer("-", TARGET_FILE), MADE1).o) == expected
    @test without_comments(with_stdin(() -> nhmmer(MADE1, "-"), TARGET_FILE).o) == expected
    @test without_comments(open(io -> nhmmer(MADE1, io), TARGET_FILE).o) == expected
    @test_throws HMMERError nhmmer("-", "-")
    # the original does not take several models with targets from the standard input
    several = write_file(contents(MADE1)^2)
    @test without_comments(with_stdin(() -> nhmmer(several, "-"), TARGET_FILE).o)[1:5] == expected[1:5]
end

@testset "i18: a long sequence" begin
    built = hmmbuild(data("3box.sto"))
    @test occursin(r"^1 +3box +22 +22 +20 +75 +22.00 +1.414"m, contents(built.o))
    @test occursin("\nMAXL  75\n", contents(built.hmmout))
    s = random_dna(HMMER.MersenneRNG(33), 4_500_000)
    lines = 60 * [0, 32_999, 32_999 + 22_000, 32_999 + 22_000 + 20_000] # of the original file
    emitted = ["AAAGGAATAGGTTTGATTAG", "AAATGAACTGTTTGATTAG", "AAATGAAATTGTTTGACTTAG"] # by hmmemit
    target = write_sequences([Sequence("random", join(s[(lines[i] + 1):lines[i + 1]] * emitted[i] for i in 1:3))])
    report(; options...) = join(split(contents(nhmmer(built.hmmout, target; options...).o)), ' ')
    o = report(; tformat = "fasta")
    for expected in (
            "Target sequences: 1 (9000000 residues searched)", "passing SSV filter: 172355 (0.0192); expected (0.02)",
            "passing bias filter: 144134 (0.016); expected (0.02)", "passing Vit filter: 17743 (0.00197); expected (0.003)",
            "passing Fwd filter: 415 (4.61e-05); expected (3e-05)", "Total number of hits: 4 (8.33e-06)",
            "0.31 14.1 4.3 random 4499980 4500000 0.57 13.3 3.7 random 3299961 3299979 " *
                "1.4 12.1 4.4 random 1979941 1979960 7.8 9.7 2.3 random 2354832 2354818",
        )
        @test occursin(expected, o)
    end
    o = report(; watson = true)
    for expected in (
            "Target sequences: 1 (4500000 residues searched)", "passing SSV filter: 84074 (0.0187); expected (0.02)",
            "passing bias filter: 69825 (0.0155); expected (0.02)", "passing Vit filter: 8940 (0.00199); expected (0.003)",
            "passing Fwd filter: 228 (5.07e-05); expected (3e-05)", "Total number of hits: 3 (1.33e-05)",
            "0.15 14.1 4.3 random 4499980 4500000 0.28 13.3 3.7 random 3299961 3299979 0.68 12.1 4.4 random 1979941 1979960",
        )
        @test occursin(expected, o)
    end
end

@testset "i21: several models" begin
    model = contents(data("3box.hmm"))
    models = write_file(model * model)
    target = data("3box-alitest.fa")
    for db in (target, HMMER.esl_reformat("afa", target).o, HMMER.esl_reformat("stockholm", target).o)
        o = contents(nhmmer(models, db).o)
        @test [m[1] for m in eachmatch(r"Total number of hits: +(\d+)", o)] == ["2", "2"]
    end
end

@testset "iss159: overlapping envelopes in the reverse strand" begin
    hits = rows(nhmmer(hmmbuild(data("iss159.sto")).hmmout, data("iss159.fa"); crick = true).tblout)
    envelopes = sort([minmax(parse(Int, r[9]), parse(Int, r[10])) for r in hits])
    @test length(envelopes) == 3
    @test all(i -> envelopes[i][2] < envelopes[i + 1][1], 1:(length(envelopes) - 1))
end
