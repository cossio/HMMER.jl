# HMMER's `testsuite/`: the "exercises" of `testsuite.sqc`, the integration tests `i*.pl`
# and `i*.sh`, and `src/hmmpress.itest.pl`.
#
# The searches of DNA are in `testsuite_dna.jl`.
#
# Not here:
# - the part of i21 about NCBI databases, which are not supported;
# - i19 and i22 (hmmpgmd, hmmpgmd_shard and hmmc2): the daemon is not ported. It is a server for
#   websites, and a Julia session already keeps databases in memory.

using Test: @test, @test_throws, @testset
import HMMER
using HMMER: HMMERError, MSA, Sequence, esl_reformat, alimask, hmmalign, hmmbuild, hmmconvert, hmmemit, hmmfetch,
    hmmlogo, hmmpress, hmmscan, hmmsearch, hmmsim, hmmstat, jackhmmer, phmmer
using Main.HMMERSampling: emit_profile, random_residues, text_sequence

const DATA = joinpath(@__DIR__, "data")
data(name) = joinpath(DATA, "testsuite", name)
tutorial(name) = joinpath(DATA, name)

function write_file(text, suffix = "")
    path = tempname() * suffix
    write(path, text)
    return path
end
write_sequences(sequences) = write_file(sprint(io -> foreach(sq -> HMMER.write_fasta(io, sq), sequences)), ".fa")
contents(path) = read(path, String)
"Fields of the rows of a table; the last is the description."
table(path, ncols) = [split(line, ' '; limit = ncols, keepempty = false) for line in eachline(path) if !startswith(line, '#')]
tblout(result) = table(result.tblout, 19)
domtblout(result) = table(result.domtblout, 23)
"The row of a sequence in a Stockholm file that is not split in blocks."
aligned(path, name) = match(Regex("^\\Q$name\\E\\s+(\\S+)", "m"), contents(path))[1]
without_comments(path) = filter(!startswith("# "), readlines(path)) # they have times and names of files

const SEQ20 = "ACDEFGHIKLMNPQRSTVWY"
const ALI20 = "# STOCKHOLM 1.0\nseq1 $SEQ20\nseq2 $SEQ20\nseq3 $SEQ20\n//\n"

# a random sample of `n` sequences from a profile, without flanking residues; `hmmemit -p --unilocal -L 0`
emit_fragments(rng, hmm, n) = HMMER.emit(rng, hmm, n; profile = true, mode = :unilocal, L = 0)

@testset "exercise hmmalign" begin
    rng = HMMER.MersenneRNG(42)
    path = data("Caudal_act.hmm")
    seqs = write_sequences(emit_fragments(rng, HMMER.read_hmm(path), 10))
    stockholm = contents(hmmalign(path, seqs).o)
    @test startswith(stockholm, "# STOCKHOLM 1.0\n")
    @test contents(hmmalign(path, seqs; informat = "fasta").o) == stockholm
    @test count(==('>'), contents(hmmalign(path, seqs; outformat = "a2m").o)) == 10
    @test contents(hmmalign(path, seqs; amino = true).o) == stockholm
    @test_throws HMMERError hmmalign(path, seqs; dna = true)
    @test count(r"^[^#\s/]"m, contents(hmmalign(path, seqs; mapali = data("Caudal_act.sto"), outformat = "pfam").o)) ==
        10 + HMMER.nseq(HMMER.read_msa(data("Caudal_act.sto")))
    trimmed = HMMER.read_sequences(hmmalign(path, seqs; trim = true).o)
    @test all(length.(trimmed) .<= length.(HMMER.read_sequences(seqs)))
end

@testset "exercise hmmbuild" begin
    name(result) = HMMER.read_hmm(result.hmmout).name
    result = hmmbuild(data("20aa.sto"))
    @test name(result) == "test"
    @test occursin(r"^1 +test +\d+ +20 +20 "m, contents(result.o))
    @test startswith(contents(result.O), "# STOCKHOLM 1.0\n")
    @test name(hmmbuild(data("20aa.sto"); n = "foo")) == "foo"
    for (option, abc) in ((:amino, HMMER.AMINO), (:dna, HMMER.DNA), (:rna, HMMER.RNA))
        hmm = HMMER.read_hmm(hmmbuild(data("M1.sto"); option => true).hmmout)
        @test (hmm.M, hmm.abc) == (1, abc)
    end
    fast = (; EmL = 10, EvL = 10, EfL = 10)
    for options in (
            (; fast = true), (; hand = true), (; symfrac = 1.0), (; fragthresh = 0.4), (; wpb = true), (; wgsc = true), (; wblosum = true),
            (; wnone = true), (; wblosum = true, wid = 0.5), (; eent = true), (; eclust = true), (; enone = true), (; eset = 1.0),
            (; eent = true, ere = 0.55), (; eent = true, esigma = 44.0), (; eclust = true, eid = 0.6), (; pnone = true), (; plaplace = true),
            (; EmL = 100), (; EmN = 250), (; EvL = 100), (; EvN = 250), (; EfL = 100), (; EfN = 250), (; Eft = 0.045),
            (; informat = "stockholm"), (; seed = 42),
        )
        @test name(hmmbuild(data("20aa.sto"); fast..., options...)) == "test"
    end
    for options in (
            (; fast = true, hand = true), (; wpb = true, wnone = true), (; eent = true, eset = 1.0), (; pnone = true, plaplace = true),
            (; wid = 0.5), (; eid = 0.5), (; hand = true, symfrac = 0.1), (; symfrac = 2), (; EmN = 0), (; Eft = 1), (; popen = 0.5), (; seed = -1),
        )
        @test_throws ArgumentError hmmbuild(data("20aa.sto"); options...)
    end
    @test_throws MethodError hmmbuild(data("20aa.sto"); nonsense = true)
end

@testset "exercise hmmsearch" begin
    rng = HMMER.MersenneRNG(42)
    sequences = [text_sequence("random$i", HMMER.AMINO, random_residues(rng, HMMER.AMINO, 100)) for i in 1:2]
    db = write_sequences(sequences)
    hmmfile = data("globins4.hmm")
    exercises = (
        (;), (; acc = true), (; noali = true), (; notextw = true), (; textw = 256),
        (; E = 0.01), (; T = 20), (; domE = 0.01), (; domT = 20),
        (; incE = 0.01), (; incT = 20), (; incdomE = 0.01), (; incdomT = 20),
        (; max = true), (; F1 = 0.03), (; F2 = 0.002), (; F3 = 0.0002), (; nobias = true), (; nonull2 = true),
        (; Z = 45_000_000), (; domZ = 45_000_000), (; seed = 42), (; tformat = "fasta"), (; cpu = 0), (; cpu = 2),
    )
    for kws in exercises
        result = hmmsearch(hmmfile, db; kws...)
        @test occursin(r"^Target sequences: +2 +\(200 residues searched\)$"m, contents(result.o))
        @test endswith(contents(result.o), r"//\n(# No hits .*\n)?\[ok\]\n")
        @test all(path -> isfile(path), result)
    end
    # `tutorial/fn3.hmm` has the thresholds of Pfam
    fn3 = HMMER.read_hmm(hmmbuild(tutorial("fn3.sto")).hmmout)
    fn3.ga, fn3.tc, fn3.nc = (8.0f0, 7.2f0), (8.0f0, 7.2f0), (7.9f0, 7.9f0)
    with_cutoffs = tempname()
    HMMER.write_hmm(with_cutoffs, fn3)
    for option in (:cut_ga, :cut_nc, :cut_tc)
        @test endswith(contents(hmmsearch(with_cutoffs, db; option => true).o), "[ok]\n")
    end
end

@testset "exercise phmmer and jackhmmer" begin
    rng = HMMER.MersenneRNG(42)
    query = tutorial("HBB_HUMAN")
    db = write_sequences([text_sequence("random$i", HMMER.AMINO, random_residues(rng, HMMER.AMINO, 100)) for i in 1:2])
    both = (
        (;), (; acc = true), (; noali = true), (; notextw = true), (; textw = 256),
        (; popen = 0.4), (; pextend = 0.6), (; mxfile = data("formats.BLOSUM62")),
        (; E = 0.01), (; T = 20), (; domE = 0.01), (; domT = 20), (; incE = 0.01), (; incT = 20), (; incdomE = 0.01), (; incdomT = 20),
        (; max = true), (; F1 = 0.03), (; F2 = 0.002), (; F3 = 0.0002), (; nobias = true), (; nonull2 = true),
        (; EmL = 100), (; EmN = 250), (; EvL = 100), (; EvN = 250), (; EfL = 100), (; EfN = 250), (; Eft = 0.045),
        (; Z = 45_000_000), (; domZ = 45_000_000), (; seed = 42), (; qformat = "fasta"), (; tformat = "fasta"),
    )
    for (program, exercises) in (phmmer => both, jackhmmer => (both..., (; N = 2))), kws in exercises
        result = program(query, db; EmL = 10, EvL = 10, EfL = 10, kws...)
        @test occursin(r"^Target sequences: +2 +\(200 residues searched\)$"m, contents(result.o))
        @test endswith(contents(result.o), "//\n[ok]\n") || endswith(contents(result.o), r"//\n# .*\n\[ok\]\n")
        @test all(isfile, result)
    end
    prefix = tempname()
    jackhmmer(query, db; EmL = 10, EvL = 10, EfL = 10, chkhmm = prefix, chkali = prefix)
    @test HMMER.read_hmm("$prefix-1.hmm").M == length(only(HMMER.read_sequences(query))) == HMMER.read_msa("$prefix-1.sto").alen
    for program in (phmmer, jackhmmer), kws in (
                (; E = 1, T = 1), (; incE = 1, incT = 1), (; max = true, F1 = 0.1), (; mx = "BLOSUM62", mxfile = data("formats.BLOSUM62")),
                (; popen = 0.5), (; textw = 10), (; cut_ga = true), (; hand = true),
            )
        @test_throws Union{ArgumentError, MethodError} program(query, db; kws...)
    end
    @test_throws ArgumentError jackhmmer(query, db; N = 0)
    @test_throws HMMERError phmmer(query, db; mx = "BLOSUM1")
    @test_throws HMMERError phmmer(query, tempname())
end

"The path of a copy of `hmmfile`, prepared for `hmmscan`."
function pressed(hmmfile)
    path = write_file(contents(hmmfile), ".hmm")
    hmmpress(path)
    return path
end

@testset "exercise hmmscan" begin
    minifam = pressed(hmmbuild(data("minifam")).hmmout)
    nmodels = length(HMMER.read_hmms(minifam))
    query = write_file(
        """
        >HBB_HUMAN Human beta hemoglobin.
        VHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKV
        KAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGK
        EFTPPVQAAYQKVVAGVANALAHKYH
        """
    )
    exercises = (
        (;), (; acc = true), (; noali = true), (; notextw = true), (; textw = 120),
        (; E = 0.01), (; T = 20), (; domE = 0.01), (; domT = 20),
        (; incE = 0.01), (; incT = 20), (; incdomE = 0.01), (; incdomT = 20), (; cut_ga = true), (; cut_nc = true), (; cut_tc = true),
        (; max = true), (; F1 = 0.03), (; F2 = 0.002), (; F3 = 0.0002), (; nobias = true), (; nonull2 = true),
        (; Z = 45_000_000), (; domZ = 45_000_000), (; seed = 42), (; qformat = "fasta"), (; cpu = 2),
    )
    for kws in exercises
        result = hmmscan(minifam, query; kws...)
        @test occursin(Regex("^Target model\\(s\\): +$nmodels +\\(", "m"), contents(result.o))
        @test endswith(contents(result.o), "//\n[ok]\n")
        @test all(isfile, result)
    end
end

@testset "exercise hmmfetch" begin
    minifam = hmmbuild(data("minifam")).hmmout
    hmms = HMMER.read_hmms(minifam)
    @test length(hmms) > 1
    @test HMMER.read_hmm(hmmfetch(minifam, "Caudal_act").o).name == "Caudal_act"
    for hmm in hmms, key in (hmm.name, hmm.acc)
        isnothing(key) || @test HMMER.read_hmm(hmmfetch(minifam, key).o).name == hmm.name
    end
    keys = write_file("# some models\n$(hmms[3].name) and a comment\n\n$(hmms[2].name)\n")
    @test [hmm.name for hmm in HMMER.read_hmms(hmmfetch(minifam, keys; f = true).o)] == [hmms[2].name, hmms[3].name]
    mktempdir() do dir
        cd(dir) do
            @test hmmfetch(minifam, "Caudal_act"; O = true).o == "Caudal_act"
            @test HMMER.read_hmm("Caudal_act").name == "Caudal_act"
        end
    end
    @test_throws ArgumentError hmmfetch(minifam, "Caudal_act"; f = true, O = true)

    # with an index, models come in the order of the keys
    @test hmmfetch(minifam; index = true).ssi == minifam * ".ssi"
    @test_throws HMMERError hmmfetch(minifam; index = true)
    for hmm in hmms, key in (hmm.name, hmm.acc)
        isnothing(key) || @test HMMER.read_hmm(hmmfetch(minifam, key).o).name == hmm.name
    end
    @test [hmm.name for hmm in HMMER.read_hmms(hmmfetch(minifam, keys; f = true).o)] == [hmms[3].name, hmms[2].name]
    @test_throws HMMERError hmmfetch(minifam, "nonexistent")
end

@testset "exercise hmmemit" begin
    path = data("Caudal_act.hmm")
    emitted(; kws...) = HMMER.read_sequences(hmmemit(path; kws...).o)
    @test only(emitted()).name == "Caudal_act-sample1"
    @test length(only(emitted(; c = true))) == HMMER.read_hmm(path).M
    @test length(emitted(; N = 10)) == 10
    for options in ((;), (; L = 50), (; var"local" = true), (; unilocal = true), (; glocal = true), (; uniglocal = true))
        @test length(emitted(; p = true, options...)) == 1
    end
    @test HMMER.nseq(HMMER.read_msa(hmmemit(path; a = true, N = 5).o)) == 5
    residues(seed) = String.(emitted(; seed, N = 4))
    @test residues(3) == residues(3) != residues(4)
    for options in ((; a = true, p = true), (; c = true, N = 2), (; L = 50), (; minl = 0.5), (; C = true, minu = 2), (; N = 0))
        @test_throws ArgumentError hmmemit(path; options...)
    end
end

@testset "exercise hmmstat, hmmlogo and hmmconvert" begin
    path = data("Caudal_act.hmm")
    hmm = HMMER.read_hmm(path)
    @test only(table(hmmstat(path).o, 10))[[1, 2, 6]] == ["1", "Caudal_act", string(hmm.M)]
    @test count(r"^\d+:"m, contents(hmmlogo(path).o)) == 2 * hmm.M
    @test count(r"^\d+:"m, contents(hmmlogo(path; no_indel = true, height_score = true).o)) == hmm.M
    @test_throws ArgumentError hmmlogo(path; height_score = true, height_relent_all = true)
    for format in ("3/a", "3/b", "3/c", "3/d", "3/e", "3/f")
        converted = hmmconvert(path; outfmt = format).o
        @test startswith(contents(converted), "HMMER$format [")
        @test HMMER.read_hmm(converted).match ≈ hmm.match atol = 1.0e-5
    end
    h2 = hmmconvert(path; var"2" = true).o
    @test startswith(contents(h2), "HMMER2.0  [")
    @test HMMER.read_hmm(h2).match ≈ hmm.match rtol = 1.0e-2
    @test_throws HMMERError hmmconvert(path; outfmt = "3/z")
    @test_throws ArgumentError hmmconvert(path; a = true, var"2" = true)
end

@testset "exercise hmmsim" begin
    path = data("Caudal_act.hmm")
    for options in (
            (;), (; a = true), (; v = true), (; fwd = true, tmin = 0.02, tmax = 0.5, tpoints = 3), (; hyb = true), (; msv = true, nu = 3.0),
            (; fast = true), (; fwd = true, fast = true, sw = true), (; ls = true), (; s = true, bgflat = true), (; bgcomp = true), (; x_no_lengthmodel = true),
        )
        result = hmmsim(path; N = 100, L = 50, EmN = 50, EvN = 50, EfN = 50, seed = 1, options...)
        rows = filter(row -> row[1] == "Caudal_act", table(result.o, 20))
        @test length(rows) == (haskey(options, :tpoints) ? 3 : 1)
        @test count(r"^-?\d+\.\d+$"m, contents(result.o)) == (haskey(options, :v) ? 100 : 0)
        @test filesize(result.xfile) == 800
        @test length(table(result.efile, 2)) == 101
        @test haskey(options, :fwd) ? filesize(result.ffile) == 0 : startswith(contents(result.ffile), "Caudal_act\t") # as in C
        @test count(==("&"), readlines(result.pfile)) == 3
        @test haskey(result, :afile) == haskey(options, :a)
    end
    for options in (
            (; fs = true, ls = true), (; vit = true, fwd = true), (; nu = 3.0), (; fast = true, ls = true), (; fast = true, hyb = true), (; a = true, fwd = true),
            (; N = 5), (; L = 0), (; tmin = 0.5), (; msv = true, nu = 0.5), (; bgflat = true, bgcomp = true),
        )
        @test_throws ArgumentError hmmsim(path; options...)
    end
end

@testset "exercise alimask" begin # not in the original
    path = data("Caudal_act.sto")
    mask(result) = HMMER.read_msa(result.postmsafile).mm
    @test findall(==(UInt8('m')), mask(alimask(path; alirange = "3-5,8-9"))) == [3, 4, 5, 8, 9]
    again = alimask(alimask(path; alirange = "3-5").postmsafile; alirange = "8-9", appendmask = true)
    @test findall(==(UInt8('m')), mask(again)) == [3, 4, 5, 8, 9]
    masked = alimask(path; modelrange = "10-20").postmsafile
    hmm = HMMER.read_hmm(hmmbuild(masked).hmmout)
    @test findall(==(UInt8('m')), hmm.mm) == 10:20
    @test keys(alimask(path; model2ali = "10-20")) == keys(alimask(path; ali2model = "10-20")) == (:o,)
    @test_throws ArgumentError alimask(path)
    @test_throws ArgumentError alimask(path; alirange = "3-5", modelrange = "3-5")
    @test_throws HMMERError alimask(path; alirange = "3-500000")
end

@testset "exercise h39: a model with one node" begin
    @test endswith(contents(hmmsearch(data("M1.hmm"), data("M1.sto")).o), "[ok]\n")
end

@testset "models of the suite" begin # built by other versions of HMMER
    for name in ("20aa", "Caudal_act", "RRM_1", "M1", "3box", "PSE", "ecori")
        hmm = HMMER.read_hmm(data("$name.hmm"))
        copy = tempname()
        HMMER.write_hmm(copy, hmm)
        @test all(f -> isequal(getfield(hmm, f), getfield(HMMER.read_hmm(copy), f)), setdiff(fieldnames(HMMER.ProfileHMM), (:abc,)))
    end
    for name in ("20aa", "M1", "3box", "PSE", "ecori")
        hmm = HMMER.read_hmm(data("$name.hmm"))
        @test HMMER.build(HMMER.read_msa(data("$name.sto")); name, hmm.abc).M == hmm.M
    end
end

@testset "i1: reproducible models" begin
    strip_date(path) = replace(contents(path), r"^DATE .*$"m => "")
    path = data("Caudal_act.sto")
    @test strip_date(hmmbuild(path).hmmout) == strip_date(hmmbuild(path).hmmout)
    msa = HMMER.read_msa(path)
    parameters(seed) = HMMER.build(msa; seed).evparam
    @test parameters(42) == parameters(42) == HMMER.build(msa).evparam
    @test parameters(42) != parameters(1)
    @test parameters(0) != parameters(0)
end

@testset "i2: reproducible searches" begin
    rng = HMMER.MersenneRNG(42)
    hmmfile = data("Caudal_act.hmm")
    hmm = HMMER.read_hmm(hmmfile)
    db = write_sequences(
        [
            emit_fragments(rng, hmm, 10);
            [text_sequence("random$i", HMMER.AMINO, random_residues(rng, HMMER.AMINO, 200)) for i in 1:100]
        ]
    )
    results = [hmmsearch(hmmfile, db; cpu) for cpu in (0, 0, 2)]
    for field in (:o, :A, :tblout, :domtblout)
        @test allequal(without_comments(r[field]) for r in results)
    end
    @test !isempty(tblout(first(results)))
    hmmdb = pressed(hmmfile)
    results = [hmmscan(hmmdb, db; cpu) for cpu in (0, 0, 2)]
    for field in (:o, :tblout, :domtblout)
        @test allequal(without_comments(r[field]) for r in results)
    end
    @test !isempty(tblout(first(results)))
    # different seeds give different results, where domains are hard to resolve
    logodds = HMMER.LogOdds(hmm, HMMER.Background(hmm.abc))
    lm = HMMER.LengthModel(400, true)
    db = write_sequences([text_sequence("s$i", hmm.abc, first(emit_profile(rng, hmm, logodds, lm))) for i in 1:50])
    @test without_comments(hmmsearch(hmmfile, db; seed = 2).o) != without_comments(hmmsearch(hmmfile, db; seed = 3).o)
end

@testset "i3: reproducible searches with sequences" begin
    query = write_file(
        """>LAR_DROME/418-503 P16621.2
        SAPRNVQVRTLSSSTMVITWEPPETPNGQVTGYKVYYTTNSNQPEASWNSQMVDNSELTT
        VSELTPHAIYTVRVQAYTSMGAGPMS
        """
    )
    # a fragment whose domains are hard to resolve
    target = write_file(
        """>sp|Q3UH53|SDK1_MOUSE/1564-1772 Protein sidekick-1 OS=Mus musculus OX=10090 GN=Sdk1 PE=1 SV=1
        PGSVSATPHTTSSVLIQWQPPRDESLNGLLQGYRIYYRELESETGMSPEPKTLKSPSALR
        AELTAQSSFKTVNSSSSLTTYELTHLKKYRRYEVIMTAYNIIGESPASVPVEVFVGEAAP
        AMAPQNVQVTPLTASQLEVTWDPPPPESQNGNIQGYKVYYWEADSRNETEKMKVLFLPEP
        VVKIKDLTSHTKYLISISAFNAAGDGPKS
        """
    )
    for program in (phmmer, jackhmmer)
        output(; options...) = without_comments(program(query, target; options...).o)
        @test output() == output()
        @test output(; seed = 1) != output(; seed = 2)
    end
end

@testset "i4: sequences of zero length" begin
    minifam = hmmbuild(data("minifam")).hmmout
    db = write_file(">foo\n>bar\nYYYYY\n")
    result = hmmsearch(minifam, db)
    @test length(collect(eachmatch(r"^Target sequences: +2 "m, contents(result.o)))) == length(HMMER.read_hmms(minifam))
    @test count("Query sequence(s): ", contents(hmmscan(pressed(minifam), db).o)) == 2
    aligned_to(key) = hmmalign(hmmfetch(minifam, key).o, db).o
    @test occursin(r"^foo +[-.]+$"m, contents(aligned_to("Caudal_act")))
    for program in (phmmer, jackhmmer)
        @test only(eachmatch(r"^Query: +(\S+)"m, contents(program(db, db).o)))[1] == "bar"
    end
end

@testset "i5: names of models" begin
    names(args...; kws...) = [hmm.name for hmm in HMMER.read_hmms(hmmbuild(args...; kws...).hmmout)]
    aa20, globins4, fn3 = data("20aa.sto"), tutorial("globins4.sto"), tutorial("fn3.sto")
    @test names(aa20) == ["test"]                 # from the alignment
    @test names(globins4) == ["globins4"]         # from the file
    @test names(fn3; n = "myname") == ["myname"]    # as asked
    together(files...) = write_file(join(contents.(files)))
    @test names(together(aa20, fn3)) == ["test", "fn3"]
    @test_throws HMMERError hmmbuild(together(aa20, fn3); n = "myname")
    @test_throws HMMERError hmmbuild(together(aa20, globins4))
    @test_throws HMMERError hmmbuild(together(globins4, aa20))
end

@testset "i6: hmmalign --mapali" begin
    sequences(path) = HMMER.read_sequences(path)
    uppercased(sequences) = [(sq.name, uppercase(String(sq))) for sq in sequences]
    original = sequences(data("Caudal_act.sto"))
    others = [Sequence("foo.$i", String(sq)) for (i, sq) in enumerate(original)]
    path = hmmalign(data("Caudal_act.hmm"), write_sequences(others); mapali = data("Caudal_act.sto")).o
    @test uppercased(sequences(path)) == uppercased([original; others])
end

@testset "i7: fragments" begin
    a, b, gap = SEQ20[1:10], SEQ20[11:20], "-"^10
    rows = [a * gap^3, gap * b * gap^2, gap^2 * a * gap, gap^3 * b]
    msafile = write_file(
        """
        # STOCKHOLM 1.0
        #=GF ID test
        $(join(["seq$i $row" for (i, row) in enumerate(rows)], "\n"))
        //
        """
    )
    result = hmmbuild(msafile)
    @test occursin(r"^1 +test +4 +40 +40 "m, contents(result.o))
    @test [aligned(result.O, "seq$i") for i in 1:4] == replace.(rows, '-' => '~')
    @test_throws HMMERError hmmbuild(msafile; fragthresh = 0.0) # no consensus columns
end

@testset "i8: nonresidues" begin
    rows = domtblout(hmmsearch(data("20aa.hmm"), write_file(">test1\nACDEFGHIK*MNPQRSTVWY\n")))
    @test [row[11] for row in rows] == ["2", "2"]                            # number of domains
    @test all(row -> (row[8], row[9]) == ("45.8", "11.8"), rows)             # score and bias of the sequence
    @test [row[14] for row in rows] == ["23.6", "28.2"]                      # scores of the domains
    row = only(domtblout(hmmsearch(data("20aa.hmm"), write_file(">test2\nACDEFGHIKL*MNPQRSTVWY\n"))))
    @test row[[11, 8, 9, 14]] == ["1", "64.6", "0.1", "64.5"]
end

@testset "i9: optional annotation" begin
    hmmfile = hmmbuild(
        write_file(
            """
            # STOCKHOLM 1.0
            #=GF ID ali1
            #=GF AC XX01234.5
            #=GF DE A test description
            seq1 $SEQ20
            seq2 $SEQ20
            seq3 $SEQ20
            //
            # STOCKHOLM 1.0
            #=GF ID ali2
            seq1 $SEQ20
            seq2 $SEQ20
            seq3 $SEQ20
            //
            """
        )
    ).hmmout
    db = write_file(
        """
        ID   test1   STANDARD;  PRT;  20 AA.
        AC   AC00001;
        DE   Sequence description
        SQ   SEQUENCE   20 AA; 99999 MW;  FFFFFFFFFFFFFFFF CRC64;
             $SEQ20
        //
        ID   test2   STANDARD;  PRT;  20 AA.
        SQ   SEQUENCE   20 AA; 99999 MW;  FFFFFFFFFFFFFFFF CRC64;
             $SEQ20
        //
        """
    )
    result = hmmsearch(hmmfile, db)
    for (rows, query) in ((domtblout(result), [4, 5]), (tblout(result), [3, 4]))
        @test length(rows) == 4
        # name, accession and description of the target; name and accession of the query
        @test [rows[1][[1, 2]]; strip(rows[1][end]); rows[1][query]] ==
            ["test1", "AC00001", "Sequence description", "ali1", "XX01234.5"]
        @test [rows[2][[1, 2]]; strip(rows[2][end])] == ["test2", "-", "-"]
        @test rows[3][query] == ["ali2", "-"]
    end
    result = hmmscan(pressed(hmmfile), db)
    for (rows, query) in ((domtblout(result), [4, 5]), (tblout(result), [3, 4]))
        @test length(rows) == 4
        @test [rows[1][[1, 2]]; strip(rows[1][end]); rows[1][query]] ==
            ["ali1", "XX01234.5", "A test description", "test1", "AC00001"]
        @test [rows[2][[1, 2]]; strip(rows[2][end])] == ["ali2", "-", "-"]
        @test rows[3][query] == ["test2", "-"]
    end
end

@testset "i10: duplicate names" begin
    longer = replace(SEQ20, 'L' => "LL")
    alignment(seq) = "# STOCKHOLM 1.0\n#=GF ID ali\nseq1 $seq\nseq2 $seq\nseq3 $seq\n//\n"
    hmmfile = hmmbuild(write_file(alignment(SEQ20) * alignment(longer))).hmmout
    sequences = write_file(">seq\n$SEQ20\n>seq\n$longer\n")
    for result in (hmmsearch(hmmfile, sequences), phmmer(sequences, sequences), jackhmmer(sequences, sequences))
        @test length(tblout(result)) == 4
    end
    @test_throws r"primary keys not unique: 'ali'" hmmpress(hmmfile)
    @test !any(isfile, hmmfile .* (".h3m", ".h3i", ".h3f", ".h3p"))
end

@testset "hmmpress.itest" begin
    minifam = hmmbuild(data("minifam")).hmmout
    nmodels = count(startswith("NAME  "), eachline(minifam))
    report = Regex("^Pressed and indexed $nmodels HMMs", "m")
    @test occursin(report, contents(hmmpress(minifam).o))
    @test_throws r"SSI index.+already exists" hmmpress(minifam)
    @test occursin(report, contents(hmmpress(minifam; f = true).o))
end

@testset "i11: changes to the alignment" begin
    msafile = write_file(
        """
        # STOCKHOLM 1.0
        s1 ACDEFG.HIK.LMNPQRSTVWY
        s2 ACDEFG.HIK.LMNPQRSTVWY
        s3 ACDEFG.HIK.LMNPQRSTVWY
        s4 ACDEFG.HIK.LMNPQRSTVWY
        s5 ACDEFG.HIK.LMNPQRSTVWY
        s6 -----G.HIK.LM---------
        s7 ACDEF-aHIK.LMNPQRSTVWY
        s8 ACDEFG.HIKa.MNPQRSTVWY
        //
        """
    )
    result = hmmbuild(msafile)
    @test match(r"processed alignment resaved to:\s+(\S+)", contents(result.o))[1] == result.O
    @test aligned(result.O, "s6") == "~~~~~GHIKLM~~~~~~~~~" # marked as a fragment
    @test aligned(result.O, "s7") == "ACDEFAHIKLMNPQRSTVWY" # no D->I transition
    @test aligned(result.O, "s8") == "ACDEFGHIKAMNPQRSTVWY" # no I->D transition
    path = hmmalign(result.hmmout, write_file(">test\nCDEFGHIKLMNPQRSTVW\n"); mapali = msafile).o
    @test aligned(path, "test") == "-CDEFG.HIK.LMNPQRSTVW-"
end

@testset "i12: deletions" begin
    deleted = replace(SEQ20, "K" => "")
    path = hmmalign(hmmbuild(write_file(ALI20)).hmmout, write_file(">test1\n$deleted\n>test2\n$deleted\n")).o
    @test aligned(path, "test1") == aligned(path, "test2") == "ACDEFGHI-LMNPQRSTVWY"
end

@testset "i13: integrity of alignments" begin
    rng = HMMER.MersenneRNG(42)
    hmmfile = data("RRM_1.hmm")
    hmm = HMMER.read_hmm(hmmfile)
    residues(path) = [(sq.name, uppercase(String(sq))) for sq in HMMER.read_sequences(path)]
    naligned = 0
    for _ in 1:5, n in (1, 10, 100), homologous in (true, false)
        sequences = homologous ? emit_fragments(rng, hmm, n) :
            [text_sequence("rand$i", hmm.abc, random_residues(rng, hmm.abc, 50)) for i in 1:n]
        fasta = write_sequences(sequences)
        # the sequences in an alignment are those given ...
        alignment = esl_reformat("fasta", hmmalign(hmmfile, fasta).o).o
        @test residues(alignment) == residues(fasta)
        # ... or, for that of the hits of a search, the parts in the table of domains
        result = HMMER.search(hmm, fasta; E = 0.01, domE = 0.01)
        rows = table(write_file(sprint(HMMER.write_domain_table, result)), 23)
        bounds = [(row[1], parse(Int, row[18]):parse(Int, row[19])) for row in rows]
        sequence = Dict(sq.name => String(sq) for sq in sequences)
        msa = MSA(result)
        hits = isnothing(msa) ? String[] : [uppercase(filter(isletter, String(copy(row)))) for row in msa.rows]
        @test hits == [sequence[name][range] for (name, range) in bounds]
        naligned += length(hits)
    end
    @test naligned > 100
end

@testset "i14: consensus sequences" begin
    msafile = write_file(
        """
        # STOCKHOLM 1.0
        seq0    ACDEFHIKLMNPQRST
        seq1    ACDEFHIKLMNPQRSK
        seq2    ACDEFHIKLMNPQRII
        seq3    ACDEFHIKLMNPQEHH
        seq4    ACDEFHIKLMN-CDGG
        seq5    ACDEFAIKLM--CDFF
        seq6    ACDEAAIKL---CCEE
        seq7    ACDAAAIK----ACDD
        seq8    ACAAAAI-----AACC
        seq9    AAAAAA------AAAA
        //
        """
    )
    for (symfrac, minl, minu, expected) in (
            (0.0, 0.0, 0.0, "ACDEFAIKLMNPQRSA"), (0.0, 0.0, 1.0, "AcdefaIKLMNPqrsa"), (0.0, 1.0, 1.0, "AxxxxxIKLMNPxxxx"),
            (0.0, 0.5, 0.8, "ACDefxIKLMNPxxxx"), (0.6, 0.5, 0.8, "ACDefxIKLMxxxx"),
        )
        hmmfile = hmmbuild(msafile; wnone = true, pnone = true, symfrac).hmmout
        @test readlines(hmmemit(hmmfile; C = true, minl, minu).o)[2] == expected
    end
end

@testset "i15: conversion of HMMER2 models" begin
    for (name, M) in (("ecori", 6), ("20aa", 20))
        path = hmmconvert(data("$name.h2.hmm")).o
        @test startswith(contents(path), "HMMER3/f [")
        @test HMMER.read_hmm(path).M == M
    end
end

@testset "i16: fragments with only insertions" begin
    result = hmmbuild(
        write_file(
            """
            # STOCKHOLM 1.0
            #=GF ID test
            #=GC RF  xxx...x
            seq1     ACD...E
            seq2     FGH...I
            seq3     KLM...N
            seqx     ---pqr-
            //
            """
        ); hand = true
    )
    @test aligned(result.O, "seqx") == "~~~pqr~"
end

"The result of `f(stdin)`, where the standard input has the contents of a file."
with_stdin(f, path) = open(io -> redirect_stdin(f, io), path)

@testset "i17: standard input" begin
    msafile = write_file(contents(data("minifam")))
    without_date(path) = filter(!startswith("DATE"), readlines(path))
    expected = hmmbuild(msafile)
    for result in (with_stdin(() -> hmmbuild("-"; informat = "stockholm"), msafile), open(hmmbuild, msafile))
        @test without_date(result.hmmout) == without_date(expected.hmmout)
        @test without_comments(result.o) == without_comments(expected.o)
        @test occursin(r"^# input alignment file: +-$"m, contents(result.o))
    end
    hmmfile = data("RRM_1.hmm")
    hmms = expected.hmmout
    seqs = write_sequences(emit_fragments(HMMER.MersenneRNG(42), HMMER.read_hmm(hmmfile), 10))
    aligned = contents(hmmalign(hmmfile, seqs).o)
    @test contents(with_stdin(() -> hmmalign("-", seqs), hmmfile).o) == aligned
    @test contents(with_stdin(() -> hmmalign(hmmfile, "-"), seqs).o) == aligned
    @test contents(open(io -> hmmalign(hmmfile, io), seqs).o) == aligned
    @test_throws HMMERError hmmalign("-", "-")
    fetched = contents(hmmfetch(hmms, "Caudal_act").o)
    @test contents(with_stdin(() -> hmmfetch("-", "Caudal_act"), hmms).o) == fetched
    @test contents(open(io -> hmmfetch(io, "Caudal_act"), hmms).o) == fetched
    # searches
    same(a, b; fields = (:o, :tblout, :domtblout)) = all(f -> without_comments(a[f]) == without_comments(b[f]), fields)
    hmm = HMMER.read_hmm(hmmfile)
    rng = HMMER.MersenneRNG(42)
    db = write_sequences(
        [
            emit_fragments(rng, hmm, 10);
            [text_sequence("random$i", HMMER.AMINO, random_residues(rng, HMMER.AMINO, 400)) for i in 1:100]
        ]
    )
    found = hmmsearch(hmmfile, db)
    @test !isempty(tblout(found))
    @test same(with_stdin(() -> hmmsearch("-", db), hmmfile), found)
    @test same(with_stdin(() -> hmmsearch(hmmfile, "-"), db), found)
    @test same(open(io -> hmmsearch(hmmfile, io), db), found)
    @test_throws r"not both" hmmsearch("-", "-")
    @test_throws r"multiple queries" with_stdin(() -> hmmsearch(hmms, "-"), db)
    @test_throws r"Can't use - for <hmmfile>" with_stdin(() -> hmmpress("-"), hmms)
    hmmdb = pressed(write_file(contents(hmmfile) * contents(data("Caudal_act.hmm"))))
    found = hmmscan(hmmdb, seqs)
    @test !isempty(tblout(found))
    @test same(with_stdin(() -> hmmscan(hmmdb, "-"), seqs), found)
    @test same(open(io -> hmmscan(hmmdb, io), seqs), found)
    @test_throws r"hmmscan cannot read" with_stdin(() -> hmmscan("-", seqs), hmmdb)
    # queries that are sequences
    records = split(contents(seqs), r"^(?=>)"m; keepempty = false)
    query, queries = write_file(records[1]), write_file(join(records[2:3]))
    expected = without_comments(phmmer(query, seqs).o)
    @test without_comments(with_stdin(() -> phmmer("-", seqs), query).o) == expected
    @test without_comments(with_stdin(() -> phmmer(query, "-"), seqs).o) == expected
    @test without_comments(with_stdin(() -> phmmer(queries, "-"), seqs).o) == without_comments(phmmer(queries, seqs).o) # not in HMMER
    @test_throws HMMERError phmmer("-", "-")
    expected = without_comments(jackhmmer(query, seqs; enone = true, N = 2).o)
    @test without_comments(with_stdin(() -> jackhmmer("-", seqs; enone = true, N = 2), query).o) == expected
    @test_throws HMMERError jackhmmer(query, "-"; enone = true, N = 2)
    # without a name in the alignment, the model needs one
    @test_throws HMMERError hmmbuild(IOBuffer(ALI20))
    @test HMMER.read_hmm(hmmbuild(IOBuffer(ALI20); n = "foo").hmmout).name == "foo"
end

@testset "missing data next to deletions" begin # not in the original; HMMER 3.4 gives this
    rows = ["~-DEFGHIK.LMNPQRSTVW-~", "~~-EFGHIK.LMNPQRSTVW~~", "ACDEFGHIK.LMNPQRSTVWYA", "ACDEFGHIKaLMNPQRSTVWYA"]
    lines = join(["seq$i $row" for (i, row) in enumerate(rows)], "\n")
    result = hmmbuild(write_file("# STOCKHOLM 1.0\n#=GF ID test\n$lines\n//\n"); amino = true)
    @test [aligned(result.O, "seq$i") for i in 1:4] == rows
end

@testset "i21: several models" begin
    hmmfile = write_file(contents(data("20aa.hmm"))^2)
    for suffix in ("fa", "sto")
        output = contents(hmmsearch(hmmfile, data("20aa-alitest.$suffix")).o)
        @test [m[1] for m in eachmatch(r"Domain search space  \(domZ\): +(\d+)", output)] == ["4", "4"]
    end
    queries = write_file(">query\n$SEQ20\n"^2)
    for (suffix, format) in (("fa", "fasta"), ("afa", "afa"), ("sto", "stockholm"))
        output = contents(phmmer(queries, data("20aa-alitest.$suffix"); tformat = format).o)
        @test [m[1] for m in eachmatch(r"Domain search space  \(domZ\): +(\d+)", output)] == ["4", "4"]
    end
    for (suffix, format) in (("fa", "fasta"), ("afa", "afa"), ("sto", "stockholm"))
        sequences = HMMER.SequenceReader(data("20aa-alitest.$suffix"); format)
        @test length.(HMMER.search(HMMER.read_hmms(hmmfile), collect(sequences))) == [4, 4]
    end
end

@testset "i23: gaps in FASTA files" begin
    db = write_file(
        """
        >badness
        -MIKQVRPTSPGRRAQTYLKTGN----ESTK---SSRSVRKKLASAVGR-SAGRISVQCR
        WRGAKKRYRIIDFKR-SKYGIEGTIEQIEYDPNRSCDIALVLYVDGERRYILSPIGLKVG
        SKVKSG--EGVDILTGNALPLKQIPVGVPVHNLEMYPKAGGKFIRGAGTAAYLTAKEGKY
        VDIKLPSGEIKKFLGDCYGTIGQVGNEEHKLVSIGKAGRAFHMGSR-PKTRGKARSD-GH
        PLAGSYSR-RVGR-QPVDKWGNLAKGGKTRR-RKHTDKFIVKSRRS-AK-----------
        -------MKQIKLNSVNYKKISLIKIGMSQQFADDSRVVPYT------------------
        -----------GL-----RLVN-AE----DKA---------LFDV---------------
        """
    )
    @test_throws HMMERError hmmsearch(data("Caudal_act.hmm"), db)
end
