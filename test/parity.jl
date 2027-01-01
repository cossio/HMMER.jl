# Output compared with that of the C programs.

using Test: @test, @testset
import HMMER
import HMMER_jll

data(name) = joinpath(@__DIR__, "data", name)

# C HMMER computes in single precision with vector instructions and mathematical functions that
# depend on the platform. This package follows what it does on x86-64 Linux to the last digit.
const EXACT = Sys.islinux() && Sys.ARCH === :x86_64

const VARIABLE = [
    "# HMM checkpoint", "# MSA checkpoint", "# CPU", "# Mc/sec", "# Date", "# Option", "# output", "# hits ", "# alignment scores", "# hmm output",
    "# number of worker", "# processed", "# Alignment of", "# MSA of", "# per-", "# pfam", "# Current", "DATE",
]
relevant_lines(path) = filter(l -> !any(p -> startswith(l, p), VARIABLE), readlines(path))

const MAX_Z = 100_000 # in the searches below
function similar_tokens(a, b)
    a == b && return true
    x, y = tryparse(Float64, a), tryparse(Float64, b)
    (isnothing(x) || isnothing(y)) && return false
    # C HMMER takes P-values below the normal range as zero on x86-64, as this package does
    # everywhere, but not on ARM. They are multiplied by the number of sequences, at most MAX_Z.
    x == 0 && 0 < y < floatmin(Float64) * MAX_Z && return true
    isnan(x) && isnan(y) && return true # the sign depends on the platform
    # coordinates, counts and lengths must be the same
    isnothing(tryparse(Int, a)) || isnothing(tryparse(Int, b)) || return false
    # a difference of 0.1 bits in a score is one of 7% in its E-value
    occursin('e', a * b) && return isapprox(x, y; rtol = 0.15)
    # scores have one decimal, and other numbers have more
    decimals = length(last(split(a, '.')))
    return isapprox(x, y; rtol = 0.05, atol = decimals == 1 ? 0.11 : decimals == 2 ? 0.02 : 0.001)
end
function similar_lines(a, b)
    occursin(" PP", a) && return occursin(" PP", b)
    s, t = split(a), split(b)
    return length(s) == length(t) && all(similar_tokens.(s, t))
end

function same_output(path, reference)
    a, b = relevant_lines(path), relevant_lines(reference)
    agree = EXACT ? (==) : similar_lines
    length(a) == length(b) && all(agree.(a, b)) && return true
    length(a) == length(b) || @info "different number of lines" length(a) length(b)
    for (x, y) in Iterators.take(Iterators.filter(((x, y),) -> !agree(x, y), zip(a, b)), 3)
        println(" Julia: ", x, "\n     C: ", y)
    end
    return false
end

# File names must differ in more than case, which macOS ignores.
const TMP = mktempdir()
tmp(name) = joinpath(TMP, name)
silently(cmd) = run(pipeline(cmd; stdout = devnull))

"Options of a program, written as in the command line."
flags(options) = [
    x for (k, v) in pairs(options) for name in (replace(string(k), "x_no_" => "x-no-"),)
        for x in (length(name) == 1 && k !== :s ? "-$name" : "--$name", string(v)) if !(v === true && x == "true")
]
"Compare the standard output of a program."
function compare(program::Symbol, arguments...; options...)
    run(pipeline(`$(getproperty(HMMER_jll, program)()) $(flags(options)) $(collect(arguments))`; stdout = tmp("expected")))
    return @test same_output(getproperty(HMMER, program)(arguments...; options...).o, tmp("expected"))
end

const MODELS = map(["globins4", "fn3", "MADE1"]) do name
    msafile = data("$name.sto")
    silently(`$(HMMER_jll.hmmbuild()) -o $(tmp("output")) -O $(tmp("processed")) $(tmp("$name.hmm")) $msafile`)
    built = HMMER.hmmbuild(msafile)
    @testset "hmmbuild $name" begin
        @test same_output(built.hmmout, tmp("$name.hmm"))
        @test same_output(built.o, tmp("output"))
        @test same_output(built.O, tmp("processed"))
    end
    name => tmp("$name.hmm")
end

"Compare the models, the summary and the alignments of `hmmbuild`."
function compare_build(msafile; options...)
    silently(`$(HMMER_jll.hmmbuild()) $(flags(options)) -o $(tmp("output")) -O $(tmp("processed")) $(tmp("model")) $msafile`)
    built = HMMER.hmmbuild(msafile; options...)
    @test same_output(built.hmmout, tmp("model"))
    @test same_output(built.o, tmp("output"))
    return @test same_output(built.O, tmp("processed"))
end

@testset "hmmbuild options" begin
    for (name, options) in (
            "globins4" => (; n = "foo", amino = true),
            "MADE1" => (; hand = true),
            "globins4" => (; fast = true, symfrac = 0.9, fragthresh = 0.9, wgsc = true, eclust = true, eid = 0.4, plaplace = true),
            "fn3" => (; wblosum = true, wid = 0.3, ere = 0.9, esigma = 100.0, pextend = 0.3),
            "fn3" => (; wnone = true, eset = 3.5, popen = 0.1, EmL = 100, EmN = 50, EvL = 90, EvN = 70, EfL = 80, EfN = 60, Eft = 0.1),
            "globins4" => (; wgsc = true, enone = true, pnone = true, maxinsertlen = 5, seed = 7),
            "MADE1" => (; w_beta = 0.001),
            "MADE1" => (; w_length = 77),
        )
        compare_build(data("$name.sto"); options...)
    end
end

@testset "hmmbuild with a score matrix" begin
    # for the alignment with one sequence; gaps have fixed probabilities also in the other
    sequence(residues) = "# STOCKHOLM 1.0\n#=GF ID one\nseq1 $residues\n//\n"
    write(
        tmp("proteins.sto"), sequence("ACDEFGHIKL-MNPQRSTVWYXACDEF"),
        "# STOCKHOLM 1.0\n#=GF ID two\nseq1 ACDEFGHIKLMNPQ\nseq2 ACD-FGHIKLMNPQ\n//\n"
    )
    write(tmp("dna1.sto"), sequence("ACGTACGTTAGCATCGATCGATNCATGCTAGCTAGC"))
    for (name, options) in (
            "proteins" => (; singlemx = true), "proteins" => (; singlemx = true, popen = 0.1, mx = "PAM30"),
            "dna1" => (; singlemx = true), "dna1" => (; singlemx = true, pextend = 0.5, w_length = 300),
        )
        compare_build(tmp("$name.sto"); options...)
    end
end

@testset "models of single sequences" begin
    residues = "ACDEFGHIKLMNPQRSTVWYBJZOUXWCCCXWWWUHHHOC"
    matrices = filter(!=("DNA1"), collect(keys(HMMER.SCORE_MATRICES)))
    examples = [
        residues => (; popen = 0.1, pextend = 0.7), "W" => (;), "X" => (;),
        residues => (; mxfile = data("testsuite/formats.BLOSUM62")), (residues => (; mx) for mx in matrices)...,
    ]
    for (residues, options) in examples
        sq = HMMER.Sequence("query", residues)
        open(io -> HMMER.write_fasta(io, sq), tmp("query.fa"), "w")
        flags = collect(Iterators.flatten(("--$k", string(v)) for (k, v) in pairs(options)))
        silently(`$(HMMER_jll.jackhmmer()) $flags -N 1 --chkhmm $(tmp("round")) $(tmp("query.fa")) $(tmp("query.fa"))`)
        HMMER.write_hmm(tmp("single"), HMMER.build(sq; options...))
        @test same_output(tmp("single"), tmp("round-1.hmm"))
    end
end

@testset "hmmfetch" begin
    several = tmp("several.hmm")
    write(several, join(read(path, String) for (_, path) in MODELS[1:2]))
    write(tmp("keys"), "fn3\n# a comment\nglobins4 too\n")
    compare(:hmmfetch, several, tmp("keys"); f = true)
    silently(`$(HMMER_jll.hmmfetch()) -o $(tmp("fetched")) $several fn3`)
    @test read(HMMER.hmmfetch(several, "fn3").o) == read(tmp("fetched"))
    # the index holds the name of the file
    silently(`$(HMMER_jll.hmmfetch()) --index $several`)
    index = several * ".ssi"
    expected = read(index)
    rm(index)
    @test HMMER.hmmfetch(several; index = true).ssi == index
    @test read(index) == expected
    compare(:hmmfetch, several, tmp("keys"); f = true)
    @test read(HMMER.hmmfetch(several, "fn3").o) == read(tmp("fetched"))
    rm(index)
end

"Difficult sequences: with several copies of a domain, mutated, fragmentary or repetitive."
function difficult_sequences(source, alphabet, n)
    rng = HMMER.MersenneRNG(1)
    roll(k) = HMMER.rand_roll(rng, k) + 1
    chance(p) = HMMER.rand_uniform(rng) < p
    random(k) = String([alphabet[roll(length(alphabet))] for _ in 1:k])
    mutate(s, p) = map(c -> chance(p) ? alphabet[roll(length(alphabet))] : c, s)
    domains = [filter(isletter, String(sq)) for sq in HMMER.read_sequences(source)]
    path = tempname()
    open(path, "w") do io
        for i in 1:n
            s = if chance(0.5)
                copies = [mutate(domains[roll(length(domains))], 0.6 * HMMER.rand_uniform(rng)) for _ in 1:[1, 1, 2, 3, 8][roll(5)]]
                chance(0.3) && (copies[1] = copies[1][(length(copies[1]) ÷ 2):end])
                join(copies, random([0, 3, 50][roll(3)])) * random(roll(60))
            elseif chance(0.3)
                random(roll(5))^roll(60)
            elseif chance(0.3)
                mutate(domains[roll(length(domains))], 0.05)^10
            else
                random(roll(600))
            end
            chance(0.1) && (s = map(c -> chance(0.1) ? 'N' : c, s))
            println(io, '>', "s$i", chance(0.5) ? " some description" : "", '\n', s)
        end
        # nothing, a single residue, and a stop codon
        println(io, ">empty\n>one\nA\n>stop\n", domains[1], alphabet == collect("ACGT") ? "" : "*", domains[1])
    end
    return path
end

function compare_search(hmmfile, seqdb; options...)
    silently(`$(HMMER_jll.hmmsearch()) $(flags(options)) -o $(tmp("output")) -A $(tmp("hits")) --tblout $(tmp("tblout")) --domtblout $(tmp("domtblout")) --pfamtblout $(tmp("pfamtblout")) $hmmfile $seqdb`)
    found = HMMER.hmmsearch(hmmfile, seqdb; options...)
    @test same_output(found.o, tmp("output"))
    @test same_output(found.A, tmp("hits"))
    @test same_output(found.tblout, tmp("tblout"))
    @test same_output(found.domtblout, tmp("domtblout"))
    return @test same_output(found.pfamtblout, tmp("pfamtblout"))
end

function compare_scan(hmmdb, seqfile; options...)
    silently(`$(HMMER_jll.hmmscan()) $(flags(options)) -o $(tmp("output")) --tblout $(tmp("tblout")) --domtblout $(tmp("domtblout")) --pfamtblout $(tmp("pfamtblout")) $hmmdb $seqfile`)
    found = HMMER.hmmscan(hmmdb, seqfile; options...)
    @test same_output(found.o, tmp("output"))
    @test same_output(found.tblout, tmp("tblout"))
    @test same_output(found.domtblout, tmp("domtblout"))
    return @test same_output(found.pfamtblout, tmp("pfamtblout"))
end

function compare_align(hmmfile, seqfile, format)
    silently(`$(HMMER_jll.hmmalign()) --outformat $format -o $(tmp("aligned")) $hmmfile $seqfile`)
    return @test same_output(HMMER.hmmalign(hmmfile, seqfile; outformat = format).o, tmp("aligned"))
end

@testset "searches with $name" for (name, hmmfile) in MODELS
    alphabet = collect(name == "MADE1" ? "ACGT" : "ACDEFGHIKLMNPQRSTVWY")
    difficult = difficult_sequences(data("$name.sto"), alphabet, 300)
    compare_search(hmmfile, difficult; cpu = 1)
    compare_search(hmmfile, difficult; Z = MAX_Z, E = 1.0e-5, cpu = 1)
    if name != "MADE1"
        compare_search(hmmfile, data("globins45.fa"); cpu = 1)
        compare_search(hmmfile, data("7LESS_DROME"); cpu = 1)
    end
    compare_align(hmmfile, difficult, "stockholm")
    compare_align(hmmfile, data("$name.sto"), "afa")
    compare(:hmmalign, hmmfile, difficult; mapali = data("$name.sto"), trim = true, outformat = "pfam")
end

# probabilities come from logarithms in the text file, and `expf` depends on the platform
same_value(a, b) = isequal(a, b)
same_value(a::Array{Float32}, b::Array{Float32}) = EXACT ? a == b : size(a) == size(b) && all(isapprox.(a, b; rtol = 1.0e-6))

const MODEL_FIELDS = setdiff(fieldnames(HMMER.ProfileHMM), (:abc,))
same_models(a, b) = length(a) == length(b) && all(f -> all(splat(same_value), zip(getfield.(a, f), getfield.(b, f))), MODEL_FIELDS)

@testset "samples and properties of $name" for (name, hmmfile) in MODELS
    compare(:hmmemit, hmmfile; seed = 7, N = 20)
    compare(:hmmemit, hmmfile; seed = 7, N = 20, a = true)
    compare(:hmmemit, hmmfile; C = true, minl = 0.3, minu = 0.6)
    for mode in (:local, :unilocal, :glocal, :uniglocal)
        compare(:hmmemit, hmmfile; seed = 7, N = 20, p = true, L = 50, mode => true)
    end
    compare(:hmmstat, hmmfile)
    for option in (:height_relent_all, :height_relent_abovebg, :height_score)
        compare(:hmmlogo, hmmfile; option => true)
    end
    for options in ((;), (; outfmt = "3/a"), (; outfmt = "3/c"), (; var"2" = true))
        compare(:hmmconvert, hmmfile; options...)
    end
    for options in ((; b = true), (; b = true, outfmt = "3/a"), (; b = true, outfmt = "3/b"))
        binary = HMMER.hmmconvert(hmmfile; options...).o
        write(tmp("binary"), read(`$(HMMER_jll.hmmconvert()) $(flags(options)) $hmmfile`))
        EXACT && @test read(binary) == read(tmp("binary"))
        @test filesize(binary) == filesize(tmp("binary"))
        @test same_models(HMMER.read_hmms(binary), HMMER.read_hmms(tmp("binary")))
        compare(:hmmconvert, binary)
    end
end

@testset "HMMER2 models" begin
    foreach(name -> compare(:hmmconvert, data("testsuite/$name.h2.hmm")), ("ecori", "20aa"))
end

@testset "alimask" begin
    for (name, options) in (
            "globins4" => (; alirange = "5-20,30-31"), "fn3" => (; modelrange = "5-20,30-31"),
            "fn3" => (; modelrange = "5-20", symfrac = 0.9, wgsc = true), "MADE1" => (; modelrange = "5-20", hand = true),
        )
        silently(`$(HMMER_jll.alimask()) -o $(tmp("output")) $(flags(options)) $(data("$name.sto")) $(tmp("masked"))`)
        result = HMMER.alimask(data("$name.sto"); options...)
        @test same_output(result.postmsafile, tmp("masked"))
        @test same_output(result.o, tmp("output"))
    end
    compare(:alimask, data("fn3.sto"); model2ali = "5-20,30-31")
    compare(:alimask, data("fn3.sto"); ali2model = "5-20,30-31")
end

@testset "hmmsim" begin
    for (name, options) in (
            "globins4" => (; vit = true, a = true), "fn3" => (; fwd = true, tmin = 0.05, tmax = 0.5, tpoints = 3), "MADE1" => (; msv = true, nu = 1.5),
            "fn3" => (; hyb = true, bgcomp = true), "MADE1" => (; ls = true), "globins4" => (; fwd = true, s = true, bgflat = true),
            "fn3" => (; fast = true), "globins4" => (; fast = true, fwd = true, x_no_lengthmodel = true), "globins4" => (; fast = true, msv = true, sw = true),
        )
        compare(:hmmsim, tmp("$name.hmm"); seed = 5, N = 200, options...)
    end
end

const OPTIONS = (
    (; T = 20, domT = 5, incT = 25.5, incdomT = 10), (; domE = 1.0e-3, incE = 1.0e-4, incdomE = 1.0e-6, domZ = 1000), (; T = 5, incE = 1),
    (; cut_ga = true), (; cut_nc = true), (; cut_tc = true, Z = 10), (; max = true, E = 1000), (; F1 = 0.3, F2 = 0.1, F3 = 0.01),
    (; nobias = true, F1 = 0.1), (; nonull2 = true), (; seed = 7), (; acc = true, noali = true), (; acc = true, textw = 150), (; notextw = true),
)

"The model for fn3, which has several domains in many sequences, with annotation that options use."
function annotated_model()
    hmm = HMMER.read_hmm(last(MODELS[2]))
    hmm.acc, hmm.desc = "PF00041.13", "Fibronectin type III domain"
    hmm.ga, hmm.tc, hmm.nc = (8.0, 7.2), (30.0, 5.0), (7.9, 7.1)
    return hmm
end

"A file with sequences like `difficult_sequences`, in a format that has accessions."
function annotated_sequences(path, n)
    sequences = HMMER.read_sequences(difficult_sequences(data("fn3.sto"), collect("ACDEFGHIKLMNPQRSTVWY"), n))
    filter!(sq -> length(sq) > 0, sequences)
    open(path, "w") do io
        println(io, "# STOCKHOLM 1.0")
        width = maximum(length, sequences)
        for (i, sq) in enumerate(sequences)
            isodd(i) && println(io, "#=GS ", sq.name, " AC ACC", i, "\n#=GS ", sq.name, " DE ", "long description "^12)
        end
        foreach(sq -> println(io, rpad(sq.name, 10), rpad(String(sq), width, '-')), sequences)
        println(io, "//")
    end
    return path
end

@testset "search options" begin
    hmmfile = tmp("annotated.hmm")
    HMMER.write_hmm(hmmfile, annotated_model())
    sequences = annotated_sequences(tmp("difficult.sto"), 150)
    foreach(options -> compare_search(hmmfile, sequences; options..., cpu = 1), OPTIONS)
    compare_search(hmmfile, sequences; tformat = "stockholm", cpu = 1)
end

"Nodes `range` of a model, calibrated as the whole."
function part(hmm, range)
    cut = HMMER.ProfileHMM(length(range), hmm.abc; name = "$(hmm.name)-$(first(range))-$(last(range))")
    nodes = [1; range .+ 1]
    cut.match, cut.insert, cut.transitions = hmm.match[:, nodes], hmm.insert[:, nodes], hmm.transitions[:, nodes]
    cut.transitions[:, end] = hmm.transitions[:, end]
    cut.evparam, cut.ga, cut.tc, cut.nc = hmm.evparam, (5.0f0, 4.0f0), (20.0f0, 20.0f0), (4.0f0, 4.0f0)
    return HMMER.with_defaults(cut)
end

"""
Press the same models with both implementations. The files must be the same and each program must
be able to use those of the other, where the C program has files in the same format.
"""
function compare_press(path, hmms)
    HMMER.write_hmm(path, hmms)
    silently(`$(HMMER_jll.hmmpress()) $path`)
    suffixes = (".h3m", ".h3i", ".h3f", ".h3p")
    original = [read(path * suffix) for suffix in suffixes]
    hmms = HMMER.read_hmms(path)
    @test same_models(hmms, HMMER.read_hmms(path * ".h3m"))
    HMMER.hmmpress(path; f = true)
    from_binary = HMMER.read_hmms(path * ".h3m") # written here, so the same on all platforms
    @test all(f -> isequal(getfield.(hmms, f), getfield.(from_binary, f)), MODEL_FIELDS)
    EXACT && @test all(read.(path .* suffixes) .== original)
    return path
end

@testset "hmmpress and hmmscan" begin
    fn3, globins = annotated_model(), HMMER.read_hmm(last(MODELS[1]))
    globins.ga, globins.tc, globins.nc = (20, 20), (30, 30), (10, 10)
    # models of many lengths, with more or fewer vectors than the registers that hold them
    hmms = [fn3; globins; [part(hmm, 1:n) for hmm in (fn3, globins) for n in 1:3:length(hmm)]; [part(globins, n:length(globins)) for n in 2:30]]
    hmmdb = compare_press(tmp("database.hmm"), hmms)
    sequences = annotated_sequences(tmp("queries.sto"), 15)
    compare_scan(hmmdb, sequences)
    foreach(options -> compare_scan(hmmdb, sequences; options...), OPTIONS)
    compare_scan(hmmdb, difficult_sequences(data("globins4.sto"), collect("ACDEFGHIKLMNPQRSTVWY"), 40); qformat = "fasta", cpu = 0)
    compare_scan(hmmdb, data("7LESS_DROME"); cpu = 1)
    compare_scan(compare_press(tmp("dna.hmm"), HMMER.read_hmms(last(MODELS[3]))), difficult_sequences(data("MADE1.sto"), collect("ACGT"), 20))
end

function compare_phmmer(seqfile, seqdb; options...)
    silently(`$(HMMER_jll.phmmer()) $(flags(options)) -o $(tmp("output")) -A $(tmp("hits")) --tblout $(tmp("tblout")) --domtblout $(tmp("domtblout")) --pfamtblout $(tmp("pfamtblout")) $seqfile $seqdb`)
    found = HMMER.phmmer(seqfile, seqdb; options...)
    for (name, path) in zip(("output", "hits", "tblout", "domtblout", "pfamtblout"), (found.o, found.A, found.tblout, found.domtblout, found.pfamtblout))
        @test same_output(path, tmp(name))
    end
    return
end

function compare_jackhmmer(seqfile, seqdb; options...)
    c, julia = mktempdir(), mktempdir()
    silently(`$(HMMER_jll.jackhmmer()) $(flags(options)) -o $(tmp("output")) -A $(tmp("hits")) --tblout $(tmp("tblout")) --domtblout $(tmp("domtblout")) --chkhmm $c/round --chkali $c/round $seqfile $seqdb`)
    found = HMMER.jackhmmer(seqfile, seqdb; chkhmm = "$julia/round", chkali = "$julia/round", options...)
    for (name, path) in zip(("output", "hits", "tblout", "domtblout"), (found.o, found.A, found.tblout, found.domtblout))
        @test same_output(path, tmp(name))
    end
    # models and alignments of each round
    @test readdir(julia) == readdir(c) != []
    for name in intersect(readdir(julia), readdir(c))
        @test same_output(joinpath(julia, name), joinpath(c, name))
    end
    return
end

@testset "phmmer and jackhmmer" begin
    queries = tmp("queries.fa")
    sequences = HMMER.read_sequences(data("fn3.sto"))
    open(io -> foreach(sq -> HMMER.write_fasta(io, sq), sequences[1:2]), queries, "w")
    open(io -> print(io, ">empty\n>short with a description\nACDEF\n"), queries, "a")
    difficult = annotated_sequences(tmp("difficult.sto"), 150)
    for compare in (compare_phmmer, compare_jackhmmer)
        compare(data("HBB_HUMAN"), data("globins45.fa"); cpu = 1)
        for options in (
                (; T = 5.5, domT = 3, incT = 20, incdomT = 12), (; E = 0.1, domE = 0.01, incE = 1.0e-5, incdomE = 1.0e-4, Z = 1000, domZ = 12), (; max = true, acc = true),
                (; popen = 0.1, pextend = 0.3, mx = "PAM120", nonull2 = true, textw = 150),
                (; mxfile = data("testsuite/formats.BLOSUM62"), EmL = 100, EmN = 150, EvL = 120, EvN = 130, EfL = 90, EfN = 110, Eft = 0.05, seed = 7, notextw = true),
            )
            compare(queries, difficult; options..., cpu = 1)
        end
    end
    for options in (
            (; N = 1), (; N = 3, fragthresh = 1.0, wgsc = true, eclust = true, eid = 0.4), (; N = 3, wblosum = true, wid = 0.4, ere = 1.0, esigma = 20.0),
            (; N = 3, wnone = true, enone = true, plaplace = true), (; N = 3, eset = 3.5, pnone = true),
        )
        compare_jackhmmer(queries, difficult; options..., cpu = 1)
    end
end

function command_flags(options)
    flags = String[]
    for (k, v) in pairs(options)
        push!(flags, length(string(k)) == 1 ? "-$k" : "--$k")
        v === true || push!(flags, string(v))
    end
    return flags
end

function compare_dna_search(query, seqdb; made_models = true, options...)
    flags = command_flags(options)
    outputs = made_models ? ["--hmmout", tmp("models")] : String[]
    # with threads, the program divides the sequences at places that depend on `--block_length`
    silently(`$(HMMER_jll.nhmmer()) $flags --cpu 0 -o $(tmp("output")) -A $(tmp("hits")) --tblout $(tmp("tblout")) --dfamtblout $(tmp("dfamtblout")) --aliscoresout $(tmp("aliscores")) $outputs $query $seqdb`)
    found = HMMER.nhmmer(query, seqdb; options..., cpu = 1)
    @test same_output(found.o, tmp("output"))
    @test same_output(found.A, tmp("hits"))
    @test same_output(found.tblout, tmp("tblout"))
    @test same_output(found.dfamtblout, tmp("dfamtblout"))
    @test same_output(found.aliscoresout, tmp("aliscores"))
    return made_models && @test same_output(found.hmmout, tmp("models"))
end

@testset "searches of DNA" begin
    model = last(MODELS[3])
    difficult = tmp("dna.fa")
    sequences = HMMER.read_sequences(difficult_sequences(data("MADE1.sto"), collect("ACGT"), 300))
    filter!(sq -> length(sq) > 0, sequences) # the program does not take empty ones
    open(io -> foreach(sq -> HMMER.write_fasta(io, sq), sequences), difficult, "w")
    # a few long sequences, with copies of the model in both strands
    rng = HMMER.MersenneRNG(5)
    residues(n) = String(HMMER.textize(HMMER.DNA, HMMER.random_sequence!(Vector{UInt8}(undef, n), rng, fill(0.25f0, 4))))
    copies = [filter(isletter, String(sq)) for sq in HMMER.read_sequences(data("MADE1.sto"))]
    long = tmp("long.fa")
    open(long, "w") do io
        for i in 1:3
            println(io, ">long$i the description\n", join(residues(20_000) * copies[HMMER.rand_roll(rng, length(copies)) + 1] for _ in 1:(4i)))
        end
    end
    for options in (
            (;), (; E = 1.0e-3), (; T = 20, incT = 40), (; incE = 1, acc = true, noali = true), (; notextw = true, watson = true), (; textw = 200, crick = true),
            (; max = true), (; F1 = 0.1, F2 = 0.05, F3 = 0.01), (; nobias = true, nonull2 = true), (; Z = 100, seed = 7), (; w_length = 90), (; w_beta = 0.001),
        )
        compare_dna_search(model, difficult; made_models = false, options...)
    end
    compare_dna_search(model, long; made_models = false)
    # other kinds of queries
    compare_dna_search(data("MADE1.sto"), long)
    compare_dna_search(data("testsuite/iss159.sto"), data("testsuite/iss159.fa"); tformat = "fasta", dna = true)
    few = tmp("few.fa")
    write(few, join(">q$i some description\n$s\n" for (i, s) in enumerate(copies[1:3])))
    compare_dna_search(few, long; qformat = "fasta")
    compare_dna_search(few, long; popen = 0.05, pextend = 0.5)
    one = tmp("one.sto")
    write(one, "# STOCKHOLM 1.0\n#=GF ID single\nq1 ", first(copies), "\n//\n")
    compare_dna_search(one, long)
    compare_dna_search(one, long; singlemx = true)

    @testset "nhmmscan" begin
        database = tmp("nucleic.hmm")
        write(database, join(read(path, String) for path in (model, data("testsuite/3box.hmm"), HMMER.hmmbuild(data("testsuite/iss159.sto")).hmmout)))
        HMMER.hmmpress(database)
        for (seqfile, options) in (
                difficult => (;), long => (;), data("testsuite/iss159.fa") => (; acc = true), long => (; max = true), long => (; watson = true, T = 10, incT = 30),
                long => (; crick = true, nonull2 = true, notextw = true), long => (; F1 = 0.1, F2 = 0.05, F3 = 0.001, seed = 7, Z = 100), long => (; nobias = true, noali = true, E = 1.0e-5),
            )
            silently(`$(HMMER_jll.nhmmscan()) $(command_flags(options)) -o $(tmp("output")) --tblout $(tmp("tblout")) --dfamtblout $(tmp("dfamtblout")) $database $seqfile`)
            found = HMMER.nhmmscan(database, seqfile; options...)
            @test same_output(found.o, tmp("output"))
            @test same_output(found.tblout, tmp("tblout"))
            @test same_output(found.dfamtblout, tmp("dfamtblout"))
        end
    end
end

include("parity_paths.jl")
