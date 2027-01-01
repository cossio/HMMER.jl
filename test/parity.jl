# Output compared with that of the C programs.

using Test: @test, @testset
import HMMER
import HMMER_jll

data(name) = joinpath(@__DIR__, "data", name)

# C HMMER computes in single precision with vector instructions and mathematical functions that
# depend on the platform. This package follows what it does on x86-64 Linux to the last digit.
const EXACT = Sys.islinux() && Sys.ARCH === :x86_64

const VARIABLE = ["# CPU", "# Mc/sec", "# Date", "# Option", "# output", "# processed", "# Alignment of", "# MSA of", "# per-", "DATE"]
relevant_lines(path) = filter(l -> !any(p -> startswith(l, p), VARIABLE), readlines(path))

const MAX_Z = 100_000 # in the searches below
function similar_tokens(a, b)
    a == b && return true
    x, y = tryparse(Float64, a), tryparse(Float64, b)
    (isnothing(x) || isnothing(y)) && return false
    # C HMMER takes P-values below the normal range as zero on x86-64, as this package does
    # everywhere, but not on ARM. They are multiplied by the number of sequences, at most MAX_Z.
    x == 0 && 0 < y < floatmin(Float64) * MAX_Z && return true
    # coordinates, counts and lengths must be the same
    isnothing(tryparse(Int, a)) || isnothing(tryparse(Int, b)) || return false
    # a difference of 0.1 bits in a score is one of 7% in its E-value
    occursin('e', a * b) && return isapprox(x, y; rtol=0.15)
    # scores have one decimal, and other numbers have more
    decimals = length(last(split(a, '.')))
    return isapprox(x, y; rtol=0.05, atol=decimals == 1 ? 0.11 : decimals == 2 ? 0.02 : 0.001)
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
silently(cmd) = run(pipeline(cmd; stdout=devnull))

"Options of a program, written as in the command line."
flags(options) = [
    x for (k, v) in pairs(options) for name in (replace(string(k), "x_no_" => "x-no-"),)
        for x in (length(name) == 1 && k !== :s ? "-$name" : "--$name", string(v)) if !(v === true && x == "true")
]
"Compare the standard output of a program."
function compare(program::Symbol, arguments...; options...)
    run(pipeline(`$(getproperty(HMMER_jll, program)()) $(flags(options)) $(collect(arguments))`; stdout=tmp("expected")))
    @test same_output(getproperty(HMMER, program)(arguments...; options...).o, tmp("expected"))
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

@testset "hmmbuild options" begin
    silently(`$(HMMER_jll.hmmbuild()) -n foo --amino -o $(tmp("output")) -O $(tmp("processed")) $(tmp("model")) $(data("globins4.sto"))`)
    built = HMMER.hmmbuild(data("globins4.sto"); n="foo", amino=true)
    @test same_output(built.hmmout, tmp("model"))
    @test same_output(built.o, tmp("output"))

    for (name, options) in (
        "MADE1" => (; hand=true),
        "globins4" => (; fast=true, symfrac=0.9, fragthresh=0.9, wgsc=true, eclust=true, eid=0.4, plaplace=true),
        "fn3" => (; wblosum=true, wid=0.3, ere=0.9, esigma=100.0, pextend=0.3),
        "fn3" => (; wnone=true, eset=3.5, popen=0.1, EmL=100, EmN=50, EvL=90, EvN=70, EfL=80, EfN=60, Eft=0.1),
        "globins4" => (; wgsc=true, enone=true, pnone=true, maxinsertlen=5, seed=7),
        "MADE1" => (; w_beta=0.001),
        "MADE1" => (; w_length=77),
    )
        silently(`$(HMMER_jll.hmmbuild()) $(flags(options)) -o $(tmp("output")) -O $(tmp("processed")) $(tmp("model")) $(data("$name.sto"))`)
        built = HMMER.hmmbuild(data("$name.sto"); options...)
        @test same_output(built.hmmout, tmp("model"))
        @test same_output(built.o, tmp("output"))
        @test same_output(built.O, tmp("processed"))
    end
end

@testset "models of single sequences" begin
    residues = "ACDEFGHIKLMNPQRSTVWYBJZOUXWCCCXWWWUHHHOC"
    matrices = filter(!=("DNA1"), collect(keys(HMMER.SCORE_MATRICES)))
    examples = [
        residues => (; popen=0.1, pextend=0.7), "W" => (;), "X" => (;),
        residues => (; mxfile=data("testsuite/formats.BLOSUM62")), (residues => (; mx) for mx in matrices)...,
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
    compare(:hmmfetch, several, tmp("keys"); f=true)
    silently(`$(HMMER_jll.hmmfetch()) -o $(tmp("fetched")) $several fn3`)
    @test read(HMMER.hmmfetch(several, "fn3").o) == read(tmp("fetched"))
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
    silently(`$(HMMER_jll.hmmsearch()) $(flags(options)) -o $(tmp("output")) -A $(tmp("hits")) --tblout $(tmp("tblout")) --domtblout $(tmp("domtblout")) $hmmfile $seqdb`)
    found = HMMER.hmmsearch(hmmfile, seqdb; options...)
    @test same_output(found.o, tmp("output"))
    @test same_output(found.A, tmp("hits"))
    @test same_output(found.tblout, tmp("tblout"))
    @test same_output(found.domtblout, tmp("domtblout"))
end

function compare_align(hmmfile, seqfile, format)
    silently(`$(HMMER_jll.hmmalign()) --outformat $format -o $(tmp("aligned")) $hmmfile $seqfile`)
    @test same_output(HMMER.hmmalign(hmmfile, seqfile; outformat=format).o, tmp("aligned"))
end

@testset "searches with $name" for (name, hmmfile) in MODELS
    alphabet = collect(name == "MADE1" ? "ACGT" : "ACDEFGHIKLMNPQRSTVWY")
    difficult = difficult_sequences(data("$name.sto"), alphabet, 300)
    compare_search(hmmfile, difficult; cpu=1)
    compare_search(hmmfile, difficult; Z=MAX_Z, E=1.0e-5, cpu=1)
    if name != "MADE1"
        compare_search(hmmfile, data("globins45.fa"); cpu=1)
        compare_search(hmmfile, data("7LESS_DROME"); cpu=1)
    end
    compare_align(hmmfile, difficult, "stockholm")
    compare_align(hmmfile, data("$name.sto"), "afa")
    compare(:hmmalign, hmmfile, difficult; mapali=data("$name.sto"), trim=true, outformat="pfam")
end

@testset "samples and properties of $name" for (name, hmmfile) in MODELS
    compare(:hmmemit, hmmfile; seed=7, N=20)
    compare(:hmmemit, hmmfile; seed=7, N=20, a=true)
    compare(:hmmemit, hmmfile; C=true, minl=0.3, minu=0.6)
    for mode in (:local, :unilocal, :glocal, :uniglocal)
        compare(:hmmemit, hmmfile; seed=7, N=20, p=true, L=50, mode => true)
    end
    compare(:hmmstat, hmmfile)
    for option in (:height_relent_all, :height_relent_abovebg, :height_score)
        compare(:hmmlogo, hmmfile; option => true)
    end
    for options in ((;), (; outfmt="3/a"), (; outfmt="3/c"), (; var"2"=true))
        compare(:hmmconvert, hmmfile; options...)
    end
end

@testset "HMMER2 models" begin
    foreach(name -> compare(:hmmconvert, data("testsuite/$name.h2.hmm")), ("ecori", "20aa"))
end

@testset "alimask" begin
    for (name, options) in (
        "globins4" => (; alirange="5-20,30-31"), "fn3" => (; modelrange="5-20,30-31"),
        "fn3" => (; modelrange="5-20", symfrac=0.9, wgsc=true), "MADE1" => (; modelrange="5-20", hand=true),
    )
        silently(`$(HMMER_jll.alimask()) -o $(tmp("output")) $(flags(options)) $(data("$name.sto")) $(tmp("masked"))`)
        result = HMMER.alimask(data("$name.sto"); options...)
        @test same_output(result.postmsafile, tmp("masked"))
        @test same_output(result.o, tmp("output"))
    end
    compare(:alimask, data("fn3.sto"); model2ali="5-20,30-31")
    compare(:alimask, data("fn3.sto"); ali2model="5-20,30-31")
end

@testset "hmmsim" begin
    for (name, options) in (
        "globins4" => (; vit=true, a=true), "fn3" => (; fwd=true, tmin=0.05, tmax=0.5, tpoints=3), "MADE1" => (; msv=true, nu=1.5),
        "fn3" => (; hyb=true, bgcomp=true), "MADE1" => (; ls=true), "globins4" => (; fwd=true, s=true, bgflat=true),
        "fn3" => (; fast=true), "globins4" => (; fast=true, fwd=true, x_no_lengthmodel=true), "globins4" => (; fast=true, msv=true, sw=true),
    )
        compare(:hmmsim, tmp("$name.hmm"); seed=5, N=200, options...)
    end
end
