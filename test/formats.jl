# Sequence and alignment file formats, compared with Easel's `esl-reformat`.

using Test: @test, @test_throws, @testset
import HMMER
import HMMER_jll

const ALIGNED = ["a2m", "afa", "clustal", "clustallike", "pfam", "phylip", "phylips", "psiblast", "selex", "stockholm"]

const ANNOTATED = """
# STOCKHOLM 1.0
#  a comment
#=GF ID   annot
#=GF AC   PF00001.1
#=GF DE   A description  with spaces
#=GF GA   25.25 10.05
#=GF TC   25.35 1e1
#=GF CC   free text
#=GS seq2 WT 0.125
#=GS seq1 WT 2.335
#=GS s3/1-10 WT 1
#=GS seq2 AC ACC2
#=GS seq1 DE first one
#=GS seq1 OS E. coli
#=GS seq1 OS K-12

seq2         ACDEFG.HIKLMNPQ
#=GR seq2 SS <<<<..>>>>.....
#=GR seq2 PP 999999.99999*99
seq1         ACDEFGAHIKLMNPQ
#=GR seq1 SA 012345678901234
s3/1-10      acd---ahik~MNPX
#=GR s3/1-10 XX 012345678901234
#=GC SS_cons <<<<..>>>>.....
#=GC PP_cons 99999.999999999
#=GC RF      xxxxxx.xxxxxxxx
#=GC foo     ABCDEFGHIJKLMNO

seq2         ACDEFG.HIK
#=GR seq2 SS <<<<..>>>>
#=GR seq2 PP 999999.999
seq1         ACDEFGAHIK
#=GR seq1 SA 0123456789
s3/1-10      acd---ahiW
#=GR s3/1-10 XX 0123456789
#=GC SS_cons <<<<..>>>>
#=GC PP_cons 99999.9999
#=GC RF      xxxxxx.xxx
#=GC foo     ABCDEFGHIJ
//
"""
const NUCLEIC = """
# STOCKHOLM 1.0
#=GF ID rnaaln
s1 ACGUACGUNNRYacguACGUACGU
s2 ACGU--GU..RYac--ACGUAC~~
s3 ACGU--GU..CYac--ACGUACnn
//
"""
const FASTA = "\n\n  >s1  desc one\r\nACDEF GHI\t*\r\nxyz\r\n\r\n>s2\n>s3 empty next\n\n\n$("ACDEFGHIKL"^13)\n\nDE"
const EMBL = """
ID   X56734; SV 1; linear; mRNA; STD; PLN; 1859 BP.
XX
AC   X56734; S46826;
DE   Trifolium repens mRNA for non-cyanogenic
DE   beta-glucosidase
SQ   Sequence 1859 BP;
     aaacaaacca aatatggatt ttattgtagc catatttgct ctgtttgtta ttagctcatt        60
     cacaattact tccacaaatg cagttgaagc                                         90
//
"""
const GENBANK = """
LOCUS       SCU49845     5028 bp    DNA             PLN       21-JUN-1999
DEFINITION  Saccharomyces cerevisiae TCP1-beta gene, partial cds; and Axl2p
            (AXL2) and Rev7p (REV7) genes, complete cds.
VERSION     U49845.1  GI:1293613
ORIGIN      
        1 gatcctccat atacaacggt atctccacct caggtttaga tctcaacaac ggaaccattg
       61 ccgacatgag
//
"""

function write_input(content, extension = "")
    path = tempname() * extension
    write(path, content)
    return path
end

"Output of the C program, or `nothing` if it fails."
function reference(format, file; informat = nothing)
    options = isnothing(informat) ? `` : `--informat $informat`
    out = IOBuffer()
    cmd = `$(HMMER_jll.esl_reformat()) $options $format $file`
    process = run(pipeline(ignorestatus(cmd); stdout = out, stderr = devnull))
    return success(process) ? String(take!(out)) : nothing
end
function reformat(format, file; kws...)
    try
        return read(HMMER.esl_reformat(format, file; kws...).o, String)
    catch e
        e isa HMMER.HMMERError || rethrow()
        return nothing
    end
end
agrees(format, file; kws...) = reformat(format, file; kws...) == reference(format, file; kws...)
sequence_fields(sq) = (sq.name, sq.acc, sq.desc)
uppercase_residues(fasta) = join((startswith(l, '>') ? l : uppercase(l) for l in eachline(IOBuffer(fasta); keep = true)))

@testset "alignment formats" begin
    @testset "$name" for (name, content) in ("annotated" => ANNOTATED, "nucleic" => NUCLEIC)
        stockholm = write_input(content)
        @testset "$informat" for informat in ALIGNED
            converted = reference(informat, stockholm)
            @test reformat(informat, stockholm) == converted
            file = write_input(converted)
            for format in [ALIGNED[1:3]; "psiblast"; "stockholm"; "fasta"]
                @test agrees(format, file)
                @test agrees(format, file; informat)
            end
        end
    end
end

@testset "several alignments" begin
    file = write_input(ANNOTATED * "\n" * NUCLEIC)
    for format in [ALIGNED; "fasta"]
        @test agrees(format, file)
    end
    @test isnothing(reformat("afa", file))
    @test length(HMMER.read_msas(file)) == 2
    @test HMMER.nseq(HMMER.read_msa(file)) == 3
    @test [HMMER.nseq(msa) for msa in HMMER.MSAReader(IOBuffer(ANNOTATED * NUCLEIC))] == [3, 3]
end

@testset "digital alignments" begin
    for (content, abc) in (ANNOTATED => HMMER.AMINO, NUCLEIC => HMMER.RNA)
        msa = HMMER.read_msa(IOBuffer(content); abc)
        for format in ALIGNED
            io = IOBuffer()
            HMMER.write_msa(io, msa, format)
            again = HMMER.read_msa(IOBuffer(take!(io)); format, abc)
            @test HMMER.nseq(again) == 3
            dealigned(m) = [HMMER.Sequence(m, i).residues for i in 1:3]
            @test dealigned(again) == dealigned(msa)
        end
    end
    @test HMMER.read_msa(IOBuffer(ANNOTATED); abc = :guess).abc === HMMER.AMINO
    @test HMMER.read_msa(IOBuffer(">a\n$("ACGU"^20)\n>b\n$("AC-U"^20)\n"); abc = :guess).abc === HMMER.RNA
    @test_throws "couldn't guess alphabet" HMMER.read_msa(IOBuffer(NUCLEIC); abc = :guess)
end

@testset "sequence formats" begin
    for (content, extension, informat) in ((FASTA, ".fa", "fasta"), (EMBL, "", "embl"), (GENBANK, ".gb", "genbank"))
        file = write_input(content, extension)
        @test !isnothing(reformat("fasta", file))
        @test agrees("fasta", file)
        @test agrees("fasta", file; informat)
        @test agrees("stockholm", file; informat)
    end
    daemon = write_input(">query some desc\nACDEFGHIKL\nMNPQ*\n//\n")
    @test agrees("fasta", daemon; informat = "daemon")

    s1, s2, s3 = HMMER.read_sequences(IOBuffer(FASTA); format = "fasta")
    @test sequence_fields(s1) == ("s1", nothing, "desc one")
    @test String(copy(s1.residues)) == "ACDEFGHI*xyz"
    @test isempty(s2.residues)
    @test length(s3) == 132
    embl = only(HMMER.read_sequences(IOBuffer(EMBL); abc = :guess))
    @test sequence_fields(embl) ==
        ("X56734", "X56734", "Trifolium repens mRNA for non-cyanogenic beta-glucosidase")
    @test embl.abc === HMMER.DNA
    @test length(embl) == 90
    genbank = only(HMMER.read_sequences(IOBuffer(GENBANK)))
    @test sequence_fields(genbank)[1:2] == ("SCU49845", "U49845.1")
end

@testset "hmmpgmd" begin
    file = write_input(FASTA, ".fa")
    without_date(s) = replace(s, r"^(#\d+ \d+ 1 \d+ \d+) .*" => s"\1")
    expected = reference("hmmpgmd", file)
    expected_map = read(file * ".map", String)
    converted = reformat("hmmpgmd", file)
    @test without_date(converted) == without_date(expected)
    @test read(file * ".map", String) == expected_map
    @test agrees("fasta", write_input(converted); informat = "hmmpgmd")
end

@testset "objects" begin
    file = write_input(ANNOTATED)
    msa = HMMER.read_msa(file)
    @test read(HMMER.esl_reformat("clustal", msa).o, String) == reference("clustal", file)
    @test read(HMMER.esl_reformat("fasta", msa).o, String) == reference("fasta", file)
    sequences = HMMER.read_sequences(file; abc = HMMER.AMINO)
    @test read(HMMER.esl_reformat("fasta", sequences).o, String) == uppercase_residues(reference("fasta", file))
    @test_throws HMMER.HMMERError HMMER.esl_reformat("afa", sequences)
end

"The fields of records, to compare them."
fields(x) = [getfield(x, name) for name in fieldnames(typeof(x))]
errormessage(f) = try
    f(); nothing
catch e
    e.msg
end

# As the manual of Julia asks of iterators with state, `isempty` and `zip` must not take records.
@testset "iteration over readers" begin
    stockholm(input) = HMMER.MSAReader(input; format = "stockholm")
    sequences(format) = input -> HMMER.SequenceReader(input; format)
    alignment = "# STOCKHOLM 1.0\ns1 ACDEF\ns2 ACDEF\n//\n"
    nosequences = "# STOCKHOLM 1.0\n#=GC RF xxx\n//\n"
    hmm = HMMER.build(HMMER.MSA(["ACDEF", "ACDEF"], ["a", "b"]; name = "tiny"); abc = HMMER.AMINO)
    hmms(; kws...) = sprint(io -> HMMER.write_hmm(io, [hmm, hmm, hmm]; kws...))
    blank = "\n  \n\t\n"
    # reader, text with several records, number of them, what can follow them, what can't
    cases = [
        (stockholm, alignment^3, 3, blank * "# a comment\n\n", "junk\n"),
        (HMMER.MSAReader, ANNOTATED * NUCLEIC, 2, blank, "# STOCKHOLM 1.0\n"),
        (sequences("stockholm"), nosequences * alignment^2 * nosequences, 4, nosequences * blank * "# a comment\n", nosequences * "junk\n"),
        (sequences("fasta"), FASTA, 3, blank, ">\n"),
        (sequences("embl"), EMBL^3, 3, blank, "junk\n"),
        (sequences("genbank"), GENBANK^3, 3, blank * "junk\n", "LOCUS       x\n"),
        (HMMER.HMMReader, hmms(), 3, blank * "# a comment\n", "junk\n"),
        (HMMER.HMMReader, hmms(binary = true), 3, blank, "junk\n"),
    ]
    for format in ("a2m", "afa", "clustal", "phylip", "psiblast", "selex") # one alignment per file
        text = reformat(format, write_input(alignment))
        push!(cases, (input -> HMMER.MSAReader(input; format), text, 1, blank, ""))
    end
    @testset "$i" for (i, (reader, text, n, tail, junk)) in enumerate(cases)
        open_reader(tail = "") = reader(IOBuffer(text * tail))
        records = fields.(collect(open_reader()))
        @test length(records) == n
        for tail in ("", tail)
            r = open_reader(tail)
            seen = []
            while !isempty(r) && !isempty(r)
                push!(seen, fields(first(r)))
            end
            @test isequal(seen, records)
            @test isempty(r) && isnothing(iterate(r))

            for pairs in (r -> zip(r, 1:(n - 1)), r -> zip(1:(n - 1), r))
                r = open_reader(tail)
                @test length(collect(pairs(r))) == n - 1
                @test isequal(fields.(collect(r)), records[n:n])
            end
        end

        # something that isn't a record is an error, also after `isempty`
        isempty(junk) && continue
        expected = errormessage(() -> collect(open_reader(junk)))
        r = open_reader(junk)
        foreach(_ -> iterate(r), 1:n)
        @test !isempty(r) && !isempty(r)
        @test !isnothing(expected) && errormessage(() -> iterate(r)) == expected
    end

    @test isempty(stockholm(IOBuffer("\n# only a comment\n")))
    @test isempty(sequences("stockholm")(IOBuffer(nosequences)))
    @test isempty(HMMER.HMMReader(IOBuffer("\n# only a comment\n")))
end

@testset "compressed input" begin
    # gzip of ">s1 desc\nACDEF\n"
    compressed = hex2bytes("1f8b08000000000002ffb32b365448492d4ee67274767175e302008b94a8b90f000000")
    sq = only(HMMER.read_sequences(write_input(compressed, ".fa.gz")))
    @test sequence_fields(sq) == ("s1", nothing, "desc")
    @test String(copy(sq.residues)) == "ACDEF"
end

@testset "malformed input" begin
    malformed = [
        "",
        "ACDEF\n",
        ">s1\nAC-DE\n",
        ">\nACDEF\n",
        ">s1\nAC\xc3DE\n",
        replace(ANNOTATED, "\n//\n" => "\n"),
        replace(ANNOTATED, "seq1         ACDEFGAHIK\n" => ""),
        replace(ANNOTATED, "ACDEFG.HIK\n" => "ACDEFG.HI\n"),
        replace(ANNOTATED, "25.25 10.05" => "high"),
        replace(NUCLEIC, "s2" => "s1"),
        replace(NUCLEIC, "s3 ACGU" => "s3 AC!U"),
        "# STOCKHOLM 1.0\n\n//\n",
        "CLUSTAL W\n\ns1 ACDEF\ns2 ACDE\n",
        "PSIBLAST\n",
        " 2 10\nseq1      ACDEFGHIKL\n",
        " 2 10\nseq1      ACDEFGHIKL\nseq2      ACDEFGHIK\n",
        ">s1\nACDEF\n>s2\nACDE\n",
        replace(EMBL, "SQ   " => "XX   "),
        replace(EMBL, "\n//\n" => "\n"),
        replace(GENBANK, "ORIGIN" => "origin"),
    ]
    for content in malformed
        file = write_input(content)
        for format in ("fasta", "afa")
            @test agrees(format, file)
        end
    end
    @test count(content -> isnothing(reformat("fasta", write_input(content))), malformed) > 15

    @test_throws "Line 3: illegal character -" HMMER.read_sequences(IOBuffer(">s1\nACD\nA-C\n"))
    @test_throws "at or near line 4" HMMER.read_msa(IOBuffer(replace(NUCLEIC, "GU..RYac" => "GU..RY")))
    file = write_input(FASTA)
    @test_throws "not a recognized output" HMMER.esl_reformat("foo", file)
    @test_throws "not a recognized input" HMMER.esl_reformat("fasta", file; informat = "foo")
    @test_throws "not supported" HMMER.esl_reformat("fasta", file; informat = "ncbi")
    @test_throws HMMER.HMMERError HMMER.esl_reformat("embl", file)
    @test_throws HMMER.HMMERError HMMER.esl_reformat("fasta", tempname())
end

"Make a random change to a text, as careless editing could do."
function damaged(rng, text)
    pick(xs) = xs[HMMER.rand_roll(rng, length(xs)) + 1]
    lines = collect.(eachline(IOBuffer(text); keep = true))
    i, j = pick(eachindex(lines)), pick(eachindex(lines))
    line = lines[i]
    character = pick(" \t\n.-~*#=>/|19xXaACGTUNBZJO_:;@")
    change = HMMER.rand_roll(rng, 9)
    change == 0 ? deleteat!(lines, i) :
        change == 1 ? insert!(lines, j, line) :
        change == 2 ? ((lines[i], lines[j]) = (lines[j], lines[i])) :
        change == 3 ? insert!(lines, i, pick((['\n'], [' ', '\n']))) :
        change == 4 ? deleteat!(line, pick(eachindex(line))) :
        change == 5 ? (line[pick(eachindex(line))] = character) :
        change == 6 ? insert!(line, pick(eachindex(line)), character) :
        change == 7 ? append!(lines, lines) : resize!(line, pick(eachindex(line)))
    return join(Iterators.flatten(lines))
end

@testset "damaged files" begin # are refused, or read in the same way
    # Two flaws of the program are not copied, and don't show up with this seed: a name at the end
    # of an EMBL line takes the line break with it, and the last sequence of a sequential PHYLIP
    # file can have a wrong length.
    rng = HMMER.MersenneRNG(2)
    stockholm = [write_input(ANNOTATED), write_input(NUCLEIC)]
    files = [(reference(format, file), format) for file in stockholm for format in ALIGNED if format != "phylips"]
    append!(files, [(FASTA, "fasta"), (EMBL, "embl"), (GENBANK, "genbank"), (">query some desc\nACDEFGHIKL\nMNPQ*\n//\n", "daemon")])
    @testset "$informat" for (content, informat) in files
        @test all(1:40) do _
            file = write_input(damaged(rng, content))
            agrees(informat in ALIGNED ? "stockholm" : "fasta", file) && agrees("fasta", file; informat)
        end
    end
end

@testset "damaged models" begin
    hmm = HMMER.build(HMMER.MSA(["ACDEF", "ACDEF"], ["a", "b"]; name = "tiny"); abc = HMMER.AMINO)
    ascii = sprint(HMMER.write_hmm, hmm)
    binary = sprint(io -> HMMER.write_hmm(io, hmm; binary = true))
    read_error(text) = try
        HMMER.read_hmms(IOBuffer(text))
    catch e
        e isa HMMER.HMMERError ? e.msg : rethrow()
    end
    number = match(r"\d\.\d{5}", ascii, findfirst("COMPO", ascii)[end]).match
    with_number(x) = replace(ascii, number => x; count = 1)
    @test only(HMMER.read_hmms(IOBuffer(with_number("1e0")))).composition[1] ≈ exp(-1)
    for x in (".", "1.2.3", "4.5~1357")
        @test endswith(read_error(with_number(x)), "invalid probability field: $x")
    end
    @test contains(read_error(replace(ascii, r"COMPO.*" => "COMPO 1.0")), "too few probability fields")
    @test endswith(read_error(replace(ascii, "//" => "")), "premature end of file")
    @test endswith(read_error(chop(binary)), "premature end of file")
    # bytes that are not text, and would end a character that started in the model
    @test contains(read_error(codeunits(binary * "\x84\n")), "format tag is '\x84'")
end
