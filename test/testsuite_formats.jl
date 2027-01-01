# Easel's tests of file formats: the unit tests of `esl_msafile*.c` and `esl_sqio.c`, and
# `testsuite/i1-degen-residues.pl` and `i3-blank-gf.pl`.

using Test: @test, @test_throws, @testset
import HMMER
using HMMER: AMINO, DNA, RNA, HMMERError, MSA, MSAReader, Sequence, SequenceReader

data(name) = joinpath(@__DIR__, "data", "testsuite", name)
include(data("alignment_formats.jl"))

const ALPHABETS = (; amino = AMINO, dna = DNA, rna = RNA)
const FORMATS = ("stockholm", "pfam", "a2m", "psiblast", "selex", "afa", "clustal", "clustallike", "phylip", "phylips")

read_text(text; kws...) = HMMER.read_msa(IOBuffer(text); kws...)
rewrite(msa, format) = sprint(io -> HMMER.write_msa(io, msa, format))
error_message(f) = try
    f()
    "no error"
catch e
    e isa HMMERError ? e.msg : rethrow()
end

plain(x) = x
plain(x::AbstractVector) = map(plain, x)
"Whether two alignments have the same sequences and annotation."
same(a::MSA, b::MSA; except = ()) =
    all(f -> f in except || plain(getfield(a, f)) == plain(getfield(b, f)), fieldnames(MSA))

@testset "good files: $(c.name)" for c in GOOD
    a2m = c.format == "a2m"
    reader = MSAReader(IOBuffer(c.text); format = a2m ? "a2m" : nothing, abc = :guess)
    # PSI-BLAST files look like SELEX files
    @test String(reader.format) == (c.format == "psiblast" ? "selex" : c.format)
    @test reader.abc === ALPHABETS[c.abc]
    c.format == "psiblast" && (reader = MSAReader(IOBuffer(c.text); format = "psiblast", reader.abc))
    digital = only(reader)
    @test (HMMER.nseq(digital), digital.alen) == (c.nseq, c.alen)
    @test all(row -> length(row) == c.alen, digital.rows)

    text = read_text(rewrite(digital, c.format); c.format)
    @test (HMMER.nseq(text), text.alen) == (c.nseq, c.alen)
    for msa in (digital, text)
        again = read_text(rewrite(msa, c.format); c.format, abc = :guess)
        # names are cut when written in PHYLIP format
        startswith(c.format, "phylip") && (digital.names = first.(digital.names, 10))
        @test same(digital, again)
    end
end

@testset "bad files: $(c.name)" for c in BAD
    msg = error_message(() -> read_text(c.text; c.format, abc = ALPHABETS[c.abc]))
    @test occursin(c.message, msg)
    isnothing(c.line) || @test endswith(msg, "at or near line $(c.line)")
end

@testset "ambiguous files: $(c.name)" for c in AMBIGUOUS
    @test occursin("it's consistent w/ both phylip, phylips", error_message(() -> read_text(c.text)))
end

@testset "small files" begin
    @test occursin("empty file/no data", error_message(() -> read_text("")))
    msg = error_message(() -> read_text("# STOCKHOLM 1.0\n"))
    @test occursin("missing // terminator", msg) && endswith(msg, "line 1")
    msg = error_message(() -> read_text("# STOCKHOLM 1.0\n//\n"))
    @test occursin("no alignment data", msg) && endswith(msg, "line 2")
    msa = read_text("\n# STOCKHOLM 1.0\n\nseq1 ACDEFGHIKL\nseq2 ACDEFGHIKL\n\n//\n\n")
    @test (HMMER.nseq(msa), msa.alen) == (2, 10)
    @test same(msa, read_text(rewrite(msa, "stockholm")))
end

@testset "wrong length in PHYLIP format" begin # not in the original, which accepts the first
    for format in ("phylip", "phylips"), copies in (2, 1)
        text = "2 3\nseq1      ACDE\nseq2      ACDE\n"^copies
        @test occursin("disagrees with header", error_message(() -> read_text(text; format)))
    end
end

@testset "several alignments in PHYLIP format" begin
    c = GOOD[findfirst(c -> c.name == "phylip good 1", GOOD)]
    reader = MSAReader(IOBuffer(c.text^3); abc = :guess)
    @test (reader.format, reader.abc) == (:phylip, ALPHABETS[c.abc])
    @test [(HMMER.nseq(msa), msa.alen) for msa in reader] == fill((c.nseq, c.alen), 3)
end

@testset "$(c.format) and Stockholm formats" for c in PAIRS, abc in (nothing, :guess)
    msa, stockholm = read_text(c.text; c.format, abc), read_text(c.stockholm; format = "stockholm", abc)
    isnothing(abc) || @test msa.abc === AMINO
    @test same(msa, stockholm)
    @test isnothing(
        HMMER.read_next(
            let r = MSAReader(IOBuffer(c.text); c.format)
                first(r); r
            end
        )
    )
    format = c.format == "clustallike" ? "clustal" : c.format
    @test same(
        read_text(rewrite(stockholm, format); format, abc),
        read_text(rewrite(msa, "stockholm"); format = "stockholm", abc),
    )
end

@testset "from any format to any other" begin
    residues = "ACDEFGHIKLMNPQRSTVWY"
    msa1 = read_text(
        """
        # STOCKHOLM 1.0
        seq1    ACDEFGHIKLMNPQRSTVWYacdefghiklmnpq------ACDEFGHIKLMNPQRSTVWYacde......mnpqrstvwyACDEFGHI______RSTVWYacdefghiklmnpqrstvwy
        seq2    $((residues * lowercase(residues))^3)
        //
        """; format = "stockholm", abc = AMINO,
    )
    # the differences allowed between formats
    function normalize(msa)
        rows = [replace(uppercase(String(copy(row))), '.' => '-') for row in msa.rows]
        return rows, msa.names
    end
    for format1 in FORMATS
        written = rewrite(msa1, format1)
        msa2 = read_text(written; format = format1 == "a2m" ? format1 : nothing)
        for format2 in FORMATS
            msa3 = read_text(rewrite(msa2, format2); format = format2 == "a2m" ? format2 : nothing)
            reader = MSAReader(IOBuffer(rewrite(msa3, format2)); format = format2, abc = :guess)
            msa4 = only(reader)
            @test normalize(msa2) == normalize(msa3)
            @test reader.abc === AMINO
            @test same(msa1, msa4; except = (:rf,))
        end
    end
end

@testset "random alignments in A2M format" begin
    rng = HMMER.MersenneRNG(42)
    for _ in 1:10
        nseq, alen = 1 + HMMER.rand_roll(rng, 100), 1 + HMMER.rand_roll(rng, 100)
        rf = [HMMER.rand_roll(rng, 2) == 1 for _ in 1:alen]
        any(rf) || continue
        # the format has no pyrrolysine (O) nor other symbols that are not letters
        symbols = filter(x -> HMMER.isresidue(AMINO, x) && HMMER.symbol(AMINO, x) != UInt8('O'), 0:(AMINO.Kp - 1))
        rows = [
            [
                HMMER.rand_roll(rng, 3) == 0 ? HMMER.gapcode(AMINO) :
                    UInt8(symbols[1 + HMMER.rand_roll(rng, length(symbols))]) for _ in 1:alen
            ] for _ in 1:nseq
        ]
        msa = MSA(rows, ["s$i" for i in 1:nseq], AMINO)
        msa.rf = [x ? UInt8('x') : UInt8('.') for x in rf]
        again = read_text(rewrite(msa, "a2m"); format = "a2m", abc = AMINO)
        # reading flushes insertions to the left, and removes columns that are not needed
        consensus = findall(==(UInt8('x')), again.rf)
        @test [row[consensus] for row in again.rows] == [row[rf] for row in rows]
        ends, ends2 = [0; findall(rf); alen + 1], [0; consensus; again.alen + 1]
        inserted(row, a, b) = filter(!=(HMMER.gapcode(AMINO)), row[(a + 1):(b - 1)])
        for j in 1:(length(ends) - 1)
            insertions = [inserted(row, ends[j], ends[j + 1]) for row in rows]
            width = maximum(length, insertions)
            @test [row[(ends2[j] + 1):(ends2[j + 1] - 1)] for row in again.rows] ==
                [[x; fill(HMMER.gapcode(AMINO), width - length(x))] for x in insertions]
        end
    end
end

@testset "sequence files" begin
    sizes(file; kws...) = [length(sq) for sq in HMMER.read_sequences(data("formats.$file"); kws...)]
    format(file) = SequenceReader(data("formats.$file"); abc = :guess).format
    @test format("fasta") == :fasta
    @test sizes("fasta") == sizes("fasta.2") == [216, 281]
    @test String.(HMMER.read_sequences(data("formats.fasta"))) == String.(HMMER.read_sequences(data("formats.fasta.2")))
    @test sizes("embl"; abc = :guess) == [1209]
    @test sizes("uniprot"; format = "uniprot", abc = :guess) == [216]
    for file in ("genbank", "genbank.2")
        @test format(file) == :genbank
        @test sizes(file; abc = :guess) == [118, 118]
    end
    @test format("stockholm.1") == :stockholm
    @test sum(sizes("stockholm.1"; abc = RNA)) == 12

    # HMMER gives the same message, with the wrong line number
    @test occursin("Line 30: illegal character %", error_message(() -> sizes("genbank.bad.1")))
    parse_text(text; kws...) = HMMER.read_sequences(IOBuffer(text); kws...)
    @test occursin("Line 2: illegal character 1", error_message(() -> parse_text(">what happens with a bad character?\nACGT1ACGT\n")))
    @test [(sq.name, sq.desc, length(sq)) for sq in parse_text(">truncated_nam")] == [("truncated_nam", nothing, 0)]
    @test [(sq.name, sq.desc, length(sq)) for sq in parse_text(">truncated in descripti")] ==
        [("truncated", "in descripti", 0)]
    @test length.(parse_text(">what happens with empty sequences?\n>we should accept them.\n")) == [0, 0]
    # the alphabet of empty sequences cannot be guessed
    @test_throws HMMERError parse_text(">seqs0\n\n>seqs1\n\n"; abc = :guess)
end

@testset "random sequences in FASTA format" begin
    rng = HMMER.MersenneRNG(42)
    roll(n) = HMMER.rand_roll(rng, n)
    rand_space() = (" ", "\t", "\n", "\n\n")[1 + roll(4)]
    for abc in (AMINO, DNA, RNA), ugly in (true, false)
        sequences = map(1:50) do i
            dsq = UInt8[roll(abc.Kp) for _ in 1:roll(400)]
            filter!(x -> !HMMER.isgap(abc, x) && !HMMER.ismissingdata(abc, x), dsq)
            Sequence("seq$i", String(HMMER.textize(abc, dsq)); desc = roll(2) == 1 ? "description $i" : nothing)
        end
        text = sprint() do io
            for sq in sequences
                ugly || (HMMER.write_fasta(io, sq); continue)
                print(io, '>', " "^roll(3), sq.name, " "^(1 + roll(3)), something(sq.desc, ""), '\n')
                for c in String(sq)
                    roll(20) == 0 && print(io, rand_space())
                    print(io, c)
                end
                print(io, roll(2) == 1 ? "\n" : "\n\n")
            end
        end
        again = HMMER.read_sequences(IOBuffer(text); format = "fasta")
        @test [(sq.name, HMMER.maybe(rstrip, sq.desc), uppercase(String(sq))) for sq in again] ==
            [(sq.name, sq.desc, uppercase(String(sq))) for sq in sequences]
        digital = HMMER.read_sequences(IOBuffer(text); format = "fasta", abc)
        @test [sq.residues for sq in digital] == [HMMER.digitize(abc, sq.residues) for sq in sequences]
        # guessing the alphabet of such sequences may fail, but only in the expected way
        for sq in sequences
            @test error_message(() -> HMMER.read_sequences(IOBuffer(sprint(HMMER.write_fasta, sq)); abc = :guess)) isa String
        end
    end
end

# i1-degen-residues
@testset "degenerate residues" begin
    path = tempname()
    for seq in ("ACGTRYMKSWHBVDN*acgtrymkswhbvdn*", "ACDEFGHIKLMNPQRSTVWYBJZOUX*acdefghiklmnpqrstvwybjzoux")
        write(path, ">test\n$seq\n")
        @test read(HMMER.esl_reformat("fasta", path).o, String) == ">test\n$seq\n"
    end
    write(path, ">test\nACGT%ACGT\n")
    @test_throws HMMERError HMMER.esl_reformat("fasta", path)
end

# i3-blank-gf
@testset "blank #=GF lines" begin
    path = tempname()
    alignment(lines) = "# STOCKHOLM 1.0\n$lines\n\nseq1  ACGTACGTACGT\nseq2  ACGTACGTACGT\n//\n"
    for lines in ("#=GF AC   \n#=GF DE   ", "#=GF AC\n#=GF DE")
        write(path, alignment(lines))
        @test_throws HMMERError HMMER.esl_reformat("stockholm", path)
    end
    for line in ("#=GF CC     ", "#=GF CC")
        write(path, alignment(line))
        @test occursin(r"^#=GF CC *$"m, read(HMMER.esl_reformat("stockholm", path).o, String))
    end
end
