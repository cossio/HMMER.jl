# The functions named like the programs are layers over those with Julia objects: they give the same.

using Random: Xoshiro
using Test: @test, @test_throws, @testset
import HMMER
using HMMER: MSA, Sequence

data(name) = joinpath(@__DIR__, "data", name)
"The text that `write(io, x)` writes for each `x`."
written(write, xs) = sprint(io -> foreach(x -> write(io, x), xs))
"The lines of a file or a text, without comments nor the line with times, which changes."
function results(text)
    lines = split(text, '\n')
    return filter(l -> !startswith(l, "#") && !startswith(l, "[ok]") && !isempty(l), lines)
end
file_results(path) = results(read(path, String))
hits_table(rs) = results(written(HMMER.write_target_table, rs))
models(hmms) = replace(written(HMMER.write_hmm, hmms), r"^DATE.*$"m => "")
file_models(path) = replace(read(path, String), r"^DATE.*$"m => "")

const GLOBINS = HMMER.read_msa(data("globins4.sto"))
GLOBINS.name = "globins4"
const FN3 = HMMER.read_msa(data("fn3.sto"))
const SINGLE = MSA([String(HMMER.Sequence(GLOBINS, 1))], ["one"]; name = "single")
const DATABASE = HMMER.read_sequences(data("globins45.fa"))
const MADE1 = HMMER.read_msa(data("MADE1.sto"))
const GENOME = HMMER.read_sequences(data("dna_target.fa"))

"Write something to a temporary file."
saved(write, x) = (path = tempname(); write(path, x); path)
saved_msas(msas) = saved((path, msas) -> open(io -> foreach(msa -> HMMER.write_msa(io, msa, "stockholm"), msas), path, "w"), msas)

@testset "hmmbuild and build" begin
    msas = [GLOBINS, FN3, SINGLE]
    path = saved_msas(msas)
    for (flags, options) in (
            (;) => (;),
            (; wgsc = true, eclust = true, eid = 0.7, plaplace = true) => (; weights = :gsc, neff = :clusters, eid = 0.7, prior = :laplace),
            (; wnone = true, eset = 3, pnone = true, symfrac = 0.3, seed = 7) => (; weights = :none, neff = 3, prior = :none, symfrac = 0.3, seed = 7),
            (; singlemx = true, mx = "BLOSUM45") => (; singlemx = true, mx = "BLOSUM45"),
        )
        files = HMMER.hmmbuild(path; flags...)
        @test models(HMMER.build(msas; options...)) == file_models(files.hmmout)
        found = HMMER.BuildResult[]
        HMMER.build(r -> push!(found, r), (msa for msa in msas); threads = 1, options...)
        @test models(r.hmm for r in found) == file_models(files.hmmout)
        @test written((io, msa) -> HMMER.write_msa(io, msa, "stockholm"), filter(!isnothing, MSA.(found))) == read(files.O, String)
        @test isnothing(MSA(last(found))) == haskey(options, :singlemx)
    end
    @test models([HMMER.build(GLOBINS; name = "other")]) == file_models(HMMER.hmmbuild(saved_msas([GLOBINS]); n = "other").hmmout)
    @test GLOBINS.name == "globins4" # the input is not modified
    @test occursin(
        "from MSA", sprint(
            show, let r = Ref{Any}()
                HMMER.build(x -> r[] = x, [SINGLE])
                r[]
            end
        )
    )
    @test isempty(HMMER.build(MSA[]))
    @test_throws ArgumentError HMMER.build(MSA[]; symfrac = 2)
    @test_throws ArgumentError HMMER.build(SINGLE; singlemx = true, mx = "PAM30", mxfile = "file")
    @test_throws HMMER.HMMERError HMMER.build([GLOBINS, MSA(["ACD"], ["a"])]) # no name
end

@testset "score matrices" begin
    matrix = HMMER.read_score_matrix(data("testsuite/formats.BLOSUM62"), HMMER.AMINO)
    query = DATABASE[1]
    expected = HMMER.build(query)
    @test HMMER.build(query; mx = matrix).match == expected.match
    @test HMMER.build(query; mx = HMMER.read_score_matrix(data("testsuite/formats.BLOSUM62"), HMMER.AMINO) .* 2).match ≈ expected.match rtol = 1.0e-3
    @test_throws ArgumentError HMMER.build(query; mx = matrix[1:4, 1:4])
end

@testset "searches" begin
    hmms = HMMER.build([GLOBINS, FN3])
    path = saved(HMMER.write_hmm, hmms)
    hmms = HMMER.read_hmms(path) # with the decimals of files
    fasta = data("globins45.fa")
    @test hits_table(HMMER.search(hmms, DATABASE; E = 1.0e-3)) == file_results(HMMER.hmmsearch(path, fasta; E = 1.0e-3).tblout)

    HMMER.hmmpress(path)
    expected = file_results(HMMER.hmmscan(path, fasta).tblout)
    @test hits_table(HMMER.scan(DATABASE, hmms)) == expected
    @test hits_table(HMMER.scan(DATABASE, HMMER.PressedDatabase(path))) == expected
    other = tempname()
    @test HMMER.press(hmms, other) == (; models = 2, accessions = count(hmm -> !isnothing(hmm.acc), hmms))
    @test length(HMMER.PressedDatabase(other)) == 2
    @test hits_table(HMMER.scan(DATABASE, HMMER.PressedDatabase(other))) == expected

    queries = DATABASE[1:2]
    queryfile = saved(HMMER.write_fasta, queries)
    @test String.(HMMER.read_sequences(queryfile)) == String.(queries)
    options = (; popen = 0.03, mx = "BLOSUM80", E = 1, seed = 3, EmN = 100)
    expected = file_results(HMMER.phmmer(queryfile, fasta; options...).tblout)
    @test hits_table(HMMER.search(queries, DATABASE; options...)) == expected
    lazy = HMMER.SearchResult[]
    HMMER.search(r -> push!(lazy, r), Iterators.filter(Returns(true), queries), DATABASE; options...)
    @test hits_table(lazy) == expected

    mxfile = data("testsuite/formats.BLOSUM62")
    last_rounds = [last(HMMER.search_iteratively(sq, DATABASE; N = 2, mxfile, weights = :gsc)) for sq in queries]
    @test hits_table(r.result for r in last_rounds) == file_results(HMMER.jackhmmer(queryfile, fasta; N = 2, mxfile, wgsc = true).tblout)
end

@testset "searches of DNA" begin
    target = data("dna_target.fa")
    consensus = Sequence("element", String(HMMER.consensus(HMMER.build(MADE1))))
    for (query, queryfile) in ((MADE1, data("MADE1.sto")), (consensus, saved(HMMER.write_fasta, [consensus])))
        for options in ((;), (; popen = 0.02, pextend = 0.6, E = 100, w_beta = 1.0e-5))
            files = HMMER.nhmmer(queryfile, target; options...)
            result = HMMER.search_dna(query, GENOME; options...)
            @test !isempty(result)
            @test hits_table([result]) == file_results(files.tblout)
            @test models([result.query]) == file_models(files.hmmout)
        end
    end
    hmm = HMMER.build(MADE1)
    path = saved(HMMER.write_hmm, hmm)
    HMMER.hmmpress(path)
    @test hits_table([HMMER.scan_dna(only(GENOME), HMMER.read_hmms(path))]) == file_results(HMMER.nhmmscan(path, target).tblout)
    @test hits_table(HMMER.search_dna([hmm, MADE1, consensus], GENOME)[1:1]) == hits_table([HMMER.search_dna(hmm, GENOME)])
    @test_throws HMMER.HMMERError HMMER.search_dna(DATABASE[1:1], GENOME) # digital proteins or text
    @test_throws HMMER.HMMERError HMMER.search_dna(GLOBINS, GENOME)
    @test_throws ArgumentError HMMER.search_dna(consensus, GENOME; popen = 1)
end

@testset "hmmsim and simulate_scores" begin
    path = saved(HMMER.write_hmm, HMMER.build(FN3))
    hmm = HMMER.read_hmm(path)
    for (flags, options) in (
            (; a = true) => (; lengths = true), (; fwd = true, EfN = 100) => (; algorithm = :forward, EfN = 100),
            (; msv = true) => (; algorithm = :msv), (; hyb = true) => (; algorithm = :hybrid),
        )
        files = HMMER.hmmsim(path; N = 50, seed = 5, flags...)
        scores = HMMER.simulate_scores(hmm; n = 50, seed = 5, options...)
        @test scores isa AbstractVector{Float64}
        @test scores == reinterpret(Float64, read(files.xfile))
        @test isnothing(scores.location) == haskey(flags, :hyb)
        @test length(scores.lengths) == (haskey(flags, :a) ? 50 : 0)
        columns = split(only(file_results(files.o)))
        fit = HMMER.fit_scores(scores)
        @test [fit.location, fit.slope] ≈ parse.(Float64, columns[3:4]) atol = 1.0e-4
    end
    scores = HMMER.simulate_scores(hmm; n = 2000, seed = 5)
    @test HMMER.fit_scores(scores).slope ≈ scores.slope rtol = 0.1
    @test HMMER.fit_scores(scores; slope = scores.slope).location ≈ scores.location atol = 1
    forward = HMMER.simulate_scores(hmm; n = 2000, seed = 5, algorithm = :forward)
    @test HMMER.fit_scores(forward; slope = 1).slope == 1
    @test HMMER.fit_scores(forward; slope = forward.slope).location + log(0.02) / forward.slope ≈ forward.location atol = 1
    @test_throws HMMER.HMMERError HMMER.fit_scores(forward; tail = 1.0e-5)
    @test_throws ArgumentError HMMER.fit_scores(forward; tail = 2)
    @test_throws ArgumentError HMMER.simulate_scores(hmm; algorithm = :msv, lengths = true)
end

@testset "other programs" begin
    hmms = HMMER.build([GLOBINS, FN3])
    path = saved(HMMER.write_hmm, hmms)
    hmms = HMMER.read_hmms(path)

    aligned = HMMER.align(hmms[1], DATABASE; trim = true, mapali = GLOBINS)
    files = HMMER.hmmalign(saved(HMMER.write_hmm, hmms[1]), data("globins45.fa"); trim = true, mapali = data("globins4.sto"))
    @test sprint(io -> HMMER.write_msa(io, aligned, "stockholm")) == read(files.o, String)

    @test models(HMMER.fetch_hmms(path, ["fn3"])) == file_models(HMMER.hmmfetch(path, "fn3").o)
    @test HMMER.index_hmms(path).models == 2
    @test [hmm.name for hmm in HMMER.fetch_hmms(path, ["fn3", "globins4"])] == ["fn3", "globins4"] # with the index

    @test sprint(HMMER.write_fasta, HMMER.emit(hmms[2], 5; seed = 2)) == read(HMMER.hmmemit(saved(HMMER.write_hmm, hmms[2]); N = 5, seed = 2).o, String)

    masked = HMMER.mask(GLOBINS, [10:20]; model = true, columns = :fast, symfrac = 0.4)
    files = HMMER.alimask(saved_msas([GLOBINS]); modelrange = 10:20, symfrac = 0.4)
    @test sprint(io -> HMMER.write_msa(io, masked, "stockholm")) == read(files.postmsafile, String)

    sequences = HMMER.unaligned_sequences(GLOBINS)
    @test length(sequences) == 4
    @test sprint(HMMER.write_fasta, sequences) == read(HMMER.esl_reformat("fasta", data("globins4.sto")).o, String)
end

@testset "random number generators of Julia" begin
    hmm = HMMER.build(FN3)
    sequences = HMMER.emit(Xoshiro(1), hmm, 20)
    @test String.(sequences) == String.(HMMER.emit(Xoshiro(1), hmm, 20)) != String.(HMMER.emit(Xoshiro(2), hmm, 20))
    @test length(HMMER.search(hmm, sequences)) == 20
    @test length(only(HMMER.emit(Xoshiro(1), hmm; profile = true, mode = :uniglocal))) > hmm.M
    @test HMMER.emit_alignment(Xoshiro(1), hmm, 3).names == ["fn3-sample$i" for i in 1:3]
end
