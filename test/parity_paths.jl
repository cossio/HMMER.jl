# More comparisons with the C programs, for the options, file formats and special cases that
# `parity.jl`, which includes this file, leaves out.

"Whether a program fails, both here and in C."
function both_fail(program::Symbol, arguments...; options...)
    c_arguments = program === :hmmbuild ? [tmp("none"); arguments...] : program === :alimask && !haskey(options, :model2ali) ? [arguments...; tmp("none")] : collect(arguments)
    cmd = `$(getproperty(HMMER_jll, program)()) $(flags(options)) $c_arguments`
    fails = !success(pipeline(cmd; stdout = devnull, stderr = devnull))
    fails || println(" C does not fail: ", program, ' ', join(c_arguments, ' '), ' ', values(options))
    return fails && try
        getproperty(HMMER, program)(arguments...; options...)
        println(" Julia does not fail: ", program, ' ', join(arguments, ' '), ' ', values(options))
        false
    catch e
        e isa Union{HMMER.HMMERError, ArgumentError} || rethrow()
        true
    end
end

"Compare the alignment and the summary of `alimask`."
function compare_mask(msafile; options...)
    silently(`$(HMMER_jll.alimask()) -o $(tmp("output")) $(flags(options)) $msafile $(tmp("masked"))`)
    result = HMMER.alimask(msafile; options...)
    @test same_output(result.postmsafile, tmp("masked"))
    return @test same_output(result.o, tmp("output"))
end

"Compare all the outputs of `hmmsim`."
function compare_simulation(hmmfile; options...)
    names = (:o, :efile, :ffile, :pfile, :xfile, (haskey(options, :a) ? (:afile,) : ())...)
    outputs = collect(Iterators.flatten(("--$name", tmp("sim.$name")) for name in names[2:end]))
    run(pipeline(`$(HMMER_jll.hmmsim()) $(flags(options)) $outputs $hmmfile`; stdout = tmp("sim.o")))
    found = HMMER.hmmsim(hmmfile; options...)
    @test keys(found) == names
    for name in names
        if name === :xfile
            a, b = (reinterpret(Float64, read(path)) for path in (found.xfile, tmp("sim.xfile")))
            @test length(a) == length(b) && (EXACT ? a == b : all(isapprox.(a, b; atol = 0.05)))
        else
            @test same_output(found[name], tmp("sim.$name"))
        end
    end
    return
end

const SUITE = joinpath(@__DIR__, "data", "testsuite")
suite(name) = joinpath(SUITE, name)
"Write a file for a test."
function input(name, content...)
    write(tmp(name), content...)
    return tmp(name)
end
"Convert a file with the C program."
converted(name, format, file) = input(name, read(`$(HMMER_jll.esl_reformat()) $format $file`))

const PROTEINS = collect("ACDEFGHIKLMNPQRSTVWY")

# annotations that models and reports show
const ANNOTATED = """
# STOCKHOLM 1.0
#=GF ID first
#=GF AC PF12345.6
#=GF DE the description of a model
#=GF GA 25.00 20.00;
#=GF TC 26.10 21.50;
#=GF NC 24.90
#=GS s1 WT 2.0
#=GS s2 WT 0.5
#=GS s3 WT 1
#=GS s4 WT 1
#=GS s5 WT 0.5
s1              ACDEFGHIKL..MNPQRSTVWYAC
s2              ACDEFGHIKLaaMNPQRSTVWYAC
s3              AC-EFGHIKL.aMNPQ-STVWYAC
s4              ---EFGHIKL..MNPQRSTV----
s5              ~~~~~~HIKW..MNP~~~~~~~~~
#=GC SS_cons    CCHHHHHHHH..CCEEEEEECCCC
#=GC RF         xxxxxxxxxx..xxx.xxxxxxxx
#=GC MM         ..mmm.......mm..........
//
# STOCKHOLM 1.0
#=GF ID second
s1              MKVLSPADKTNVKAAWGKVGAHAGEYGAEALERM
s2              MKHLTPEEKSAVTALWGKV--NVDEVGGEALGRL
s3              MKVLSEGEWQLVLHVWAKVEADVAGHGQDILIRL
//
"""
const NUCLEIC = """
# STOCKHOLM 1.0
#=GF ID nucleic
#=GF GA 12.50;
#=GF TC 20.00;
#=GF NC 5.00;
s1              ACGUACGUNNRYacguACGUACGUGGCAUUACGGAUCCGAU
s2              ACGU--GUACRYac--ACGUACGUGGCAUUACG--UCCGAU
s3              ACGU--GUACCYac--ACGUACAAGGCAUUACGGAUCCGAU
#=GC RF         xxxxxxxxxxxx....xxxxxxxxxxxxxxxxxxxxxxxxx
#=GC SS_cons    <<<<............>>>>.....................
//
"""

const TWO_MSAS, ANNOTATED_MSA = input("two.sto", ANNOTATED), input("annotated.sto", first(split(ANNOTATED, "//")), "//\n")
const NUCLEIC_MSA = input("nucleic.sto", NUCLEIC)
# a file with several models
const SEVERAL = input("several.hmm", read(HMMER.hmmbuild(TWO_MSAS).hmmout), read(last(MODELS[1])), read(last(MODELS[2])))

@testset "alignments to build models from" begin
    for options in (
            (;), (; cpu = 1), (; wpb = true, eent = true, fast = true), (; pextend = 0.2), (; popen = 0.01), (; symfrac = 0.0), (; symfrac = 1.0),
            (; eset = 0.5), (; eclust = true), (; fragthresh = 0.0), (; fragthresh = 1.0, wnone = true), (; ere = 0.3, esigma = 10.0), (; wblosum = true), (; singlemx = true), (; maxinsertlen = 5),
        )
        compare_build(TWO_MSAS; options...)
    end
    compare_build(ANNOTATED_MSA; hand = true)
    for options in (
            (;), (; hand = true), (; wgsc = true, eclust = true), (; plaplace = true, w_beta = 0.1), (; pnone = true), (; popen = 0.05, pextend = 0.6), (; w_beta = 0),
            (; wblosum = true, enone = true), (; EmL = 50, EvL = 60, EfL = 70, Eft = 0.2, seed = 3), (; maxinsertlen = 6),
        )
        compare_build(NUCLEIC_MSA; rna = true, options...)
    end
    for name in ("20aa", "3box", "Caudal_act", "PSE", "ecori", "iss159")
        compare_build(suite("$name.sto"))
    end
    compare_build(suite("M1.sto"); amino = true)
    compare_build(suite("formats.stockholm.1"))
    compare_build(suite("20aa-alitest.afa"); informat = "afa")
    # alignments without a name take that of the file
    for format in ("stockholm", "a2m", "afa", "clustal", "clustallike", "pfam", "phylip", "phylips", "psiblast", "selex")
        file = converted("unnamed.$format", format, data("globins4.sto"))
        format == "phylips" || compare_build(file)
        compare_build(file; informat = format, amino = true)
    end
    compare_build(converted("unnamed.afa", "afa", data("MADE1.sto")); dna = true)
    @test both_fail(:hmmbuild, input("bad.sto", replace(ANNOTATED, "s3              AC-E" => "s3              AC~E")))
end

@testset "a deep alignment" begin
    # the consensus columns come from a sample of the sequences
    rng = HMMER.MersenneRNG(3)
    roll(k) = HMMER.rand_roll(rng, k) + 1
    for (name, n, fragments) in (("deep", 140_000, 10), ("fragments", 50_500, 2))
        open(tmp("$name.sto"), "w") do io
            println(io, "# STOCKHOLM 1.0")
            for i in 1:n
                row = [roll(4) == 1 ? PROTEINS[roll(20)] : roll(9) == 1 ? '-' : PROTEINS[j] for j in 1:12]
                i % fragments == 0 && (row[(2 + roll(3)):end] .= '-')
                i % 3 == 0 || (row[5] = '-')
                println(io, "s", i, ' ', String(row))
            end
            println(io, "//")
        end
        compare_build(tmp("$name.sto"); EvN = 10, EmN = 10, EfN = 100)
    end
end

@testset "formats of models" begin
    nucleic = HMMER.hmmbuild(NUCLEIC_MSA; rna = true).hmmout
    for path in (SEVERAL, nucleic, last(MODELS[3]))
        compare(:hmmstat, path)
        compare(:hmmlogo, path; no_indel = true)
        for outfmt in ("3/a", "3/b", "3/c", "3/d", "3/e", "3/f")
            compare(:hmmconvert, path; outfmt)
            old = input("old.hmm", read(`$(HMMER_jll.hmmconvert()) --outfmt $outfmt $path`))
            for program in (:hmmconvert, :hmmstat, :hmmlogo)
                compare(program, old)
            end
        end
        compare(:hmmconvert, path; a = true)
        compare(:hmmconvert, path; var"2" = true)
        old = input("old.hmm", read(`$(HMMER_jll.hmmconvert()) -2 $path`))
        compare(:hmmconvert, old)
    end
    for name in ("20aa", "3box", "Caudal_act", "M1", "PSE", "RRM_1", "ecori", "globins4"), program in (:hmmconvert, :hmmstat, :hmmlogo)
        compare(program, suite("$name.hmm"))
    end
    # lines that the programs of this version do not write
    model = replace(read(suite("20aa.hmm"), String), r"^DATE"m => "COM   [1] a command\nCOM   [2] another one\nDATE", " 2.68618" => " 0.268618e1")
    compare(:hmmconvert, input("commands.hmm", model))
    model = replace(read(suite("ecori.h2.hmm"), String), r"^NAME .*$"m => "NAME  ecori\nACC   PF1\nDESC  some words", r"^COM"m => "GA    10.1 9.0\nTC    12.0 11.5\nNC    8.0 7.0\nCOM"; count = 2)
    compare(:hmmconvert, input("ecori2.hmm", model))
    compare(:hmmstat, tmp("ecori2.hmm"))
    model = read(suite("20aa.hmm"), String)
    for bad in (model[1:1500], "", replace(model, "STATS LOCAL MSV" => "STATS LOCAL XYZ"))
        @test both_fail(:hmmconvert, input("bad.hmm", bad))
    end
end

@testset "fetching models" begin
    several = input("indexed.hmm", read(SEVERAL))
    names = [hmm.name for hmm in HMMER.read_hmms(several)]
    accessions = filter(!isnothing, [hmm.acc for hmm in HMMER.read_hmms(several)])
    write(tmp("keys"), join([reverse(names); accessions], '\n'))
    rm(several * ".ssi"; force = true)
    function compare_fetch()
        foreach(key -> compare(:hmmfetch, several, key), [names[1:2]; accessions])
        compare(:hmmfetch, several, tmp("keys"); f = true)
        @test both_fail(:hmmfetch, several, "nothing")
    end
    compare_fetch()
    run(pipeline(`$(HMMER_jll.hmmfetch()) --index $several`; stdout = tmp("summary")))
    index = read(several * ".ssi")
    @test both_fail(:hmmfetch, several; index = true)
    compare_fetch()
    rm(several * ".ssi")
    @test same_output(HMMER.hmmfetch(several; index = true).o, tmp("summary"))
    @test read(several * ".ssi") == index
    # the option to name the output file as the model
    cd(mktempdir()) do
        silently(`$(HMMER_jll.hmmfetch()) -O $several first`)
        expected = read("first")
        rm("first")
        @test read(HMMER.hmmfetch(several, "first"; O = true).o) == read("first") == expected
    end
end

@testset "hmmalign: formats and options" begin
    proteins, nucleic = converted("globins.fa", "fasta", data("globins4.sto")), converted("made.fa", "fasta", data("MADE1.sto"))
    for outformat in ("stockholm", "a2m", "afa", "clustal", "clustallike", "pfam", "phylip", "phylips", "psiblast", "selex")
        compare(:hmmalign, last(MODELS[1]), proteins; outformat)
        compare(:hmmalign, last(MODELS[3]), nucleic; outformat, trim = true)
    end
    compare(:hmmalign, last(MODELS[1]), data("globins45.fa"); amino = true, trim = true, informat = "fasta")
    compare(:hmmalign, last(MODELS[3]), input("rna.fa", replace(read(nucleic, String), r"T(?=[A-Z]+$)"m => "U")); dna = true)
    compare(:hmmalign, last(MODELS[2]), data("fn3.sto"); mapali = data("fn3.sto"), informat = "stockholm")
    compare(:hmmalign, last(MODELS[1]), suite("formats.uniprot"))
    compare(:hmmalign, last(MODELS[1]), suite("formats.fasta"))
    # models with all the annotations, and a mask
    for (name, text, options) in (("masked", read(ANNOTATED_MSA, String), (;)), ("masked2", read(ANNOTATED_MSA, String), (; hand = true)), ("masked3", NUCLEIC, (; rna = true)))
        msafile = input("$name.sto", text)
        silently(`$(HMMER_jll.hmmbuild()) $(flags(options)) $(tmp("$name.hmm")) $msafile`)
        compare(:hmmalign, tmp("$name.hmm"), msafile)
        compare(:hmmalign, tmp("$name.hmm"), msafile; mapali = msafile)
        compare(:hmmalign, tmp("$name.hmm"), msafile; mapali = msafile, trim = true, outformat = "pfam")
    end
    @test both_fail(:hmmalign, last(MODELS[1]), proteins; dna = true)
    @test both_fail(:hmmalign, last(MODELS[1]), proteins; mapali = data("fn3.sto"))
    @test both_fail(:hmmalign, last(MODELS[1]), proteins; informat = "embl")
end

@testset "hmmemit: other options" begin
    for path in (SEVERAL, last(MODELS[3]))
        for options in (
                (; c = true), (; C = true), (; C = true, minl = 0.5), (; C = true, minu = 0.5), (; C = true, minl = 1.0, minu = 1.0), (; seed = 1), (; seed = 2, N = 3, p = true),
                (; seed = 3, N = 5, p = true, L = 1), (; seed = 5, a = true), (; seed = 6, N = 5, p = true, uniglocal = true, L = 0), (; seed = 123456789, N = 100),
            )
            compare(:hmmemit, path; options...)
        end
    end
end

@testset "alimask: other options" begin
    for (msafile, options) in (
            ANNOTATED_MSA => (; alirange = "1-2", appendmask = true), ANNOTATED_MSA => (; modelrange = "3-3,20-21", appendmask = true, hand = true), ANNOTATED_MSA => (; alirange = "20..24"),
            NUCLEIC_MSA => (; modelrange = "5-9", rna = true, fragthresh = 0.9), NUCLEIC_MSA => (; modelrange = "5-9", rna = true, wblosum = true, wid = 0.9), NUCLEIC_MSA => (; alirange = "1-41", rna = true, outformat = "pfam"),
            data("fn3.sto") => (; modelrange = "1-2", wnone = true, informat = "stockholm", amino = true), data("fn3.sto") => (; modelrange = "1-2,4-5", wpb = true, fast = true, seed = 3),
            converted("unnamed.afa", "afa", data("globins4.sto")) => (; modelrange = "10-12", informat = "afa"),
        )
        compare_mask(msafile; options...)
    end
    for (msafile, options) in (
            ANNOTATED_MSA => (; model2ali = "1-5,11-12"), ANNOTATED_MSA => (; ali2model = "11-13,1-24,12-12"), ANNOTATED_MSA => (; ali2model = "11-12"), NUCLEIC_MSA => (; ali2model = "1-41,13-16", rna = true),
            ANNOTATED_MSA => (; model2ali = "1-21", hand = true),
        )
        compare(:alimask, msafile; options...)
    end
    for options in ((; model2ali = "1-50"), (; alirange = "5-3"), (; alirange = "0-3"), (; alirange = "1-500"), (; modelrange = "5"), (; modelrange = "x-y"), (; model2ali = "0-2"))
        @test both_fail(:alimask, ANNOTATED_MSA; options...)
    end
end

@testset "hmmsim: other options" begin
    for options in (
            (;), (; v = true, a = true, sw = true), (; a = true, s = true), (; a = true, ls = true), (; fs = true, L = 30, N = 10), (; fwd = true, tmin = 0.03, tmax = 0.1, tpoints = 4, tlinear = true),
            (; fwd = true, sw = true, EfL = 50, EfN = 100, Eft = 0.1), (; fwd = true, ls = true), (; msv = true, EmL = 50, EmN = 100), (; EvL = 50, EvN = 100, x_no_lengthmodel = true), (; hyb = true, sw = true),
            (; msv = true, bgflat = true), (; fast = true, fwd = true), (; fast = true, vit = true, sw = true), (; fast = true, msv = true), (; msv = true, nu = 3.0), (; pthresh = 0.5, bgcomp = true, fwd = true), (; hyb = true, x_no_lengthmodel = true),
            (; fast = true, fwd = true, sw = true, bgflat = true),
        )
        compare_simulation(SEVERAL; seed = 11, N = 50, options...)
        compare_simulation(last(MODELS[3]); seed = 12, N = 50, options...)
    end
    @test both_fail(:hmmsim, suite("20aa.hmm"); N = 9) # too few
end

"Run `f` with a file as the standard input."
with_input(f, path) = open(io -> redirect_stdin(f, io), path)

"Compare the main report of a program that reads `path` from the standard input, which an argument `-` stands for."
function compare_piped(program::Symbol, path, arguments...; options...)
    run(pipeline(`$(getproperty(HMMER_jll, program)()) $(flags(options)) $(collect(arguments))`; stdin = path, stdout = tmp("expected")))
    return @test same_output(with_input(() -> getproperty(HMMER, program)(arguments...; options...), path).o, tmp("expected"))
end

"Sequences that models of a file emit, with others around them."
function emitted_sequences(name, hmmfile, n; seed = 1)
    return input(name, read(`$(HMMER_jll.hmmemit()) -p -L 60 -N $n --seed $seed $hmmfile`))
end

@testset "input from streams and in other formats" begin
    hmmfile, fasta, queries = last(MODELS[1]), converted("globins.fa", "fasta", data("globins4.sto")), data("HBB_HUMAN")
    compare_piped(:hmmsearch, fasta, hmmfile, "-"; cpu = 1)
    compare_piped(:hmmsearch, hmmfile, "-", fasta; cpu = 1)
    compare_piped(:hmmalign, fasta, hmmfile, "-")
    compare_piped(:hmmalign, hmmfile, "-", fasta)
    compare_piped(:hmmstat, hmmfile, "-")
    compare_piped(:hmmconvert, hmmfile, "-")
    compare_piped(:hmmemit, hmmfile, "-"; seed = 3)
    compare_piped(:hmmfetch, hmmfile, "-", "globins4")
    compare_piped(:phmmer, queries, "-", fasta; cpu = 1)
    compare_piped(:phmmer, fasta, queries, "-"; cpu = 1)
    compare_piped(:jackhmmer, queries, "-", fasta; cpu = 1, N = 2)
    compare_piped(:alimask, data("fn3.sto"), "-"; model2ali = "2-10", informat = "stockholm")
    @test both_fail(:hmmsearch, SEVERAL, "-")
    @test both_fail(:hmmsearch, "-", "-")
    hmmdb = compare_press(tmp("small.hmm"), HMMER.read_hmms(SEVERAL))
    compare_piped(:hmmscan, fasta, hmmdb, "-"; cpu = 0)
    compare_scan(hmmdb, data("globins4.sto"); qformat = "stockholm", cpu = 0)
    compare_scan(hmmdb, fasta; cpu = 4)
    for format in ("a2m", "afa", "clustal", "pfam", "phylip", "psiblast", "selex", "stockholm")
        database = converted("database.$format", format, data("globins4.sto"))
        compare_search(hmmfile, database; cpu = 1, tformat = format)
        compare_phmmer(queries, database; cpu = 1, tformat = format)
    end
    for (name, format) in (("embl", "embl"), ("uniprot", "uniprot"), ("genbank", "genbank"), ("fasta", "fasta"))
        compare_phmmer(suite("formats.$name"), suite("formats.$name"); cpu = 1, qformat = format, tformat = format, max = true)
    end
    compare_search(SEVERAL, suite("formats.uniprot"); cpu = 1, max = true, E = 1000)
    @test both_fail(:hmmsearch, hmmfile, fasta; tformat = "embl")
    @test both_fail(:hmmsearch, hmmfile, tmp("missing"))
    @test both_fail(:phmmer, tmp("missing"), fasta)
    @test both_fail(:hmmscan, hmmfile, fasta) # without `hmmpress`
    repeated = input("repeated.fa", read(fasta), read(fasta), replace(read(fasta, String), ">" => ">a"))
    compare_search(hmmfile, repeated; cpu = 1) # many ties
    compare_phmmer(queries, repeated; cpu = 1)
    for cutoff in (:cut_ga, :cut_nc, :cut_tc)
        @test both_fail(:hmmsearch, suite("20aa.hmm"), fasta; (; cutoff => true)...) # the model doesn't have them
    end
end

@testset "small, annotated and nucleic models" begin
    suite_models = [suite("$name.hmm") for name in ("20aa", "3box", "Caudal_act", "M1", "PSE", "RRM_1", "ecori")]
    annotated = HMMER.hmmbuild(ANNOTATED_MSA; hand = true).hmmout
    nucleic = HMMER.hmmbuild(NUCLEIC_MSA; rna = true).hmmout
    for (i, hmmfile) in enumerate([suite_models; SEVERAL; annotated; nucleic])
        database = emitted_sequences("emitted.fa", hmmfile, 10; seed = i)
        compare_search(hmmfile, database; cpu = 1)
        compare_search(hmmfile, database; cpu = 4, acc = true, T = -5, domT = -5, incT = 3, incdomT = 3)
        compare_search(hmmfile, database; cpu = 1, max = true, nonull2 = true)
        hmmfile == SEVERAL && continue
        compare(:hmmalign, hmmfile, database)
        compare(:hmmalign, hmmfile, database; trim = true, outformat = "pfam")
    end
    compare_search(annotated, tmp("emitted.fa"); cpu = 1, cut_ga = true)
    # all the codes for residues
    for (hmmfile, residues) in ((last(MODELS[1]), "ACDEFGHIKLMNPQRSTVWYBJZOUX"), (last(MODELS[3]), "ACGTRYMKSWHBVDN"))
        database = emitted_sequences("emitted.fa", hmmfile, 6)
        rng = HMMER.MersenneRNG(8)
        odd = map(c -> HMMER.rand_roll(rng, 5) == 0 ? residues[HMMER.rand_roll(rng, length(residues)) + 1] : c, join(filter(!startswith('>'), readlines(database))))
        # ending with a normal residue: to choose the case of other codes, C reads past the
        # end of an array at the last position of a query
        codes = input("codes.fa", read(database), ">odd\n", odd, "A\n>allx\n", residues[end]^100, "A\n")
        compare_search(hmmfile, codes; cpu = 1, E = 100)
        compare(:hmmalign, hmmfile, codes)
        hmmfile == last(MODELS[1]) || continue
        compare_phmmer(codes, codes; cpu = 1)
        compare_jackhmmer(codes, codes; cpu = 1, N = 3)
    end
end

"A mix of the options of searches, where those that exclude each other don't appear together."
function mixed_options(rng, program)
    chance(p) = HMMER.rand_uniform(rng) < p
    pick(xs...) = xs[HMMER.rand_roll(rng, length(xs)) + 1]
    isdna = program in (:nhmmer, :nhmmscan)
    options = Pair{Symbol, Any}[]
    add(p, name, xs...) = chance(p) && push!(options, name => pick(xs...))
    if program in (:hmmsearch, :hmmscan, :nhmmer, :nhmmscan) && chance(0.15)
        push!(options, pick(:cut_ga, :cut_nc, :cut_tc) => true)
    else
        for (E, T) in (isdna ? ((:E, :T), (:incE, :incT)) : ((:E, :T), (:domE, :domT), (:incE, :incT), (:incdomE, :incdomT)))
            chance(0.3) ? push!(options, E => pick(1.0e-10, 1.0e-3, 0.5, 20, 1000)) : add(0.3, T, -10, 0, 5.5, 12.3, 25)
        end
    end
    if chance(0.15)
        push!(options, :max => true)
    else
        foreach(name -> add(0.2, name, 1.0e-4, 0.01, 0.2, 1.0), (:F1, :F2, :F3))
        add(0.2, :nobias, true)
    end
    add(0.2, :nonull2, true)
    add(0.3, :Z, 1, 45, 1.0e6)
    isdna || add(0.3, :domZ, 1, 45, 1.0e6)
    add(0.3, :seed, 1, 7, 4000000)
    add(0.3, :acc, true)
    add(0.2, :noali, true)
    chance(0.2) ? push!(options, :notextw => true) : add(0.3, :textw, 120, 133, 200)
    isdna && add(0.3, pick(:watson, :crick), true)
    if program in (:phmmer, :jackhmmer)
        add(0.3, :popen, 0.0, 0.01, 0.2)
        add(0.3, :pextend, 0.0, 0.2, 0.8)
        add(0.3, :mx, "PAM30", "PAM240", "BLOSUM45", "BLOSUM90")
    end
    if program === :jackhmmer
        add(0.5, :N, 1, 2, 4)
        add(0.2, :fragthresh, 0.0, 0.8)
        add(0.5, pick(:wpb, :wgsc, :wblosum, :wnone), true)
        add(0.5, pick(:eent, :eclust, :enone), true)
        add(0.3, pick(:pnone, :plaplace), true)
    end
    return (; options...)
end
const MIXES = parse(Int, get(ENV, "HMMER_TEST_MIXES", "6")) # of options, for each program

@testset "mixed options of $program" for (i, program) in enumerate((:hmmsearch, :hmmscan, :phmmer, :jackhmmer))
    rng = HMMER.MersenneRNG(100 + i)
    hmm = annotated_model()
    hmmdb = compare_press(tmp("mixed-$program.hmm"), [hmm; part(hmm, 1:30); part(hmm, 20:70)])
    sequences = annotated_sequences(tmp("mixed.sto"), 60)
    open(io -> foreach(sq -> HMMER.write_fasta(io, sq), HMMER.read_sequences(data("fn3.sto"))[3:5]), tmp("mixed.fa"), "w")
    for _ in 1:MIXES
        options = mixed_options(rng, program)
        program === :hmmsearch ? compare_search(hmmdb, sequences; options..., cpu = 1) :
            program === :hmmscan ? compare_scan(hmmdb, sequences; options..., cpu = 0) :
            program === :phmmer ? compare_phmmer(tmp("mixed.fa"), sequences; options..., cpu = 1) :
            compare_jackhmmer(tmp("mixed.fa"), sequences; options..., cpu = 1)
    end
end

"Compare all results of nhmmscan."
function compare_dna_scan(hmmdb, seqfile; options...)
    silently(`$(HMMER_jll.nhmmscan()) $(command_flags(options)) --cpu 0 -o $(tmp("output")) --tblout $(tmp("tblout")) --dfamtblout $(tmp("dfamtblout")) $hmmdb $seqfile`)
    found = HMMER.nhmmscan(hmmdb, seqfile; options...)
    for name in (:tblout, :dfamtblout)
        @test same_output(getproperty(found, name), tmp(string(name)))
    end
    return @test same_output(found.o, tmp("output"))
end

"Sequences of DNA with copies of others, many with mutations, in both strands."
function dna_sequences(name, copies, lengths; seed = 1, between = 300, mutated = 0.1)
    rng = HMMER.MersenneRNG(seed)
    residue() = "ACGT"[HMMER.rand_roll(rng, 4) + 1]
    complement = Dict(zip("ACGTUN", "TGCAAN"))
    path = tmp(name)
    open(path, "w") do io
        for (i, n) in enumerate(lengths)
            println(io, ">seq$i number $i")
            for _ in 1:n
                copy = [HMMER.rand_uniform(rng) < mutated ? residue() : c for c in copies[HMMER.rand_roll(rng, length(copies)) + 1]]
                HMMER.rand_roll(rng, 2) == 0 && (copy = [get(complement, c, 'N') for c in reverse(copy)])
                println(io, String([residue() for _ in 1:between]), String(copy))
            end
        end
    end
    return path
end
aligned_residues(msafile) = [uppercase(filter(isletter, String(sq))) for sq in HMMER.read_sequences(msafile)]

@testset "other searches of DNA" begin
    copies = aligned_residues(data("MADE1.sto"))
    genome = dna_sequences("genome.fa", copies, (5, 20))
    model = last(MODELS[3])
    query = input("query.fa", ">one the description\n", copies[1], "\n")
    aligned = converted("made1.afa", "afa", data("MADE1.sto"))
    # formats of the queries
    compare_dna_search(query, genome)
    compare_dna_search(aligned, genome; qformat = "afa")
    three = input("three.afa", (">" * record for record in split(read(aligned, String), '>')[2:4])...)
    compare_dna_search(three, genome; qformat = "afa", qsingle_seqs = true, E = 1.0e-5)
    compare_dna_search(converted("three.sto", "stockholm", three), genome; qformat = "stockholm", qsingle_seqs = true, E = 1.0e-5)
    @test both_fail(:nhmmer, aligned, genome) # aligned sequences or not?
    @test both_fail(:nhmmer, model, genome; qsingle_seqs = true)
    @test both_fail(:nhmmer, query, genome; qformat = "embl")
    @test both_fail(:nhmmer, last(MODELS[1]), genome)
    compare_dna_search(query, genome; rna = true)
    compare_dna_search(converted("made1.rna", "stockholm", data("MADE1.sto")), genome; rna = true)
    compare_dna_search(query, converted("genome.sto", "stockholm", input("equal.fa", (">$i\n$(copies[1])\n" for i in 1:5)...)); tformat = "stockholm")
    # nothing to find
    compare_dna_search(model, input("nothing.fa", ">a\nACGTGTCA\n>b\n", "ACGT"^50, "\n"); made_models = false, tformat = "fasta", dna = true)
    compare_dna_search(model, genome; made_models = false, incE = 1.0e-50)
    # scores of substitutions
    matrix = input("dna.mat", "    A  C  G  T\n A  5 -4 -3 -4\n C -4  5 -4 -3\n G -3 -4  5 -4\n T -4 -3 -4  5\n")
    compare_dna_search(query, genome; mxfile = matrix)
    compare_dna_search(query, genome; mxfile = matrix, popen = 0.02, pextend = 0.3)
    # annotated models
    annotated = HMMER.hmmbuild(NUCLEIC_MSA; rna = true).hmmout
    HMMER.hmmpress(annotated)
    cutoffs = input("cutoffs.hmm", replace(read(model, String), r"^CKSUM.*$"m => s"\0\nGA    25.00 25.00;\nTC    30.00 30.00;\nNC    12.00 12.00;"))
    rna = dna_sequences("rna.fa", aligned_residues(NUCLEIC_MSA), (10, 10))
    compare_dna_search(annotated, rna; made_models = false)
    compare_dna_scan(annotated, rna)
    hmmdb = input("dna-models.hmm", read(cutoffs), read(suite("3box.hmm")))
    HMMER.hmmpress(hmmdb)
    compare_dna_scan(hmmdb, genome)
    for cutoff in (:cut_ga, :cut_nc, :cut_tc)
        compare_dna_search(cutoffs, genome; made_models = false, (; cutoff => true)...)
        @test both_fail(:nhmmer, suite("3box.hmm"), genome; (; cutoff => true)...)
    end
end

@testset "a long array of repeats" begin # longer than the longest window
    repeats = dna_sequences("repeats.fa", aligned_residues(data("MADE1.sto"))[1:1], (1300,); between = 3, mutated = 0.0)
    compare_dna_search(last(MODELS[3]), repeats; made_models = false)
end

@testset "mixed options of $program" for (i, program) in enumerate((:nhmmer, :nhmmscan))
    rng = HMMER.MersenneRNG(200 + i)
    genome = dna_sequences("genome.fa", aligned_residues(data("MADE1.sto")), (5, 20, 1); seed = i)
    cutoffs = "GA    25.00 25.00;\nTC    30.00 30.00;\nNC    12.00 12.00;"
    model = input("dna-$program.hmm", replace(read(last(MODELS[3]), String), r"^CKSUM.*$"m => SubstitutionString("\\0\n$cutoffs")))
    HMMER.hmmpress(model)
    for _ in 1:MIXES
        options = mixed_options(rng, program)
        program === :nhmmer ? compare_dna_search(model, genome; made_models = false, options...) : compare_dna_scan(model, genome; options...)
    end
end
