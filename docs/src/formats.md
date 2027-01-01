# File formats

## Names of the formats

The format of a file is detected from its name and contents. To be sure, or if the detection fails, give its name: as `format` to the functions that read sequences and alignments, and as `informat`, `qformat` or `tformat` to those named like the programs.

| Name | Contents | Read | Write |
|:-----|:---------|:----:|:-----:|
| `"fasta"` | sequences | ✓ | ✓ |
| `"uniprot"`, `"embl"` | sequences in the text formats of UniProt and EMBL | ✓ | |
| `"genbank"`, `"ddbj"` | sequences in the text formats of GenBank and DDBJ | ✓ | |
| `"hmmpgmd"` | sequences for the search daemon of HMMER | ✓ | ✓ |
| `"stockholm"`, `"pfam"` | alignments with annotation; `"pfam"` has each sequence in a single line | ✓ | ✓ |
| `"afa"` | alignment, aligned FASTA | ✓ | ✓ |
| `"a2m"` | alignment of UCSC, with consensus columns | ✓ | ✓ |
| `"clustal"`, `"clustallike"` | alignment of Clustal, and of programs with a similar format, such as MUSCLE | ✓ | ✓ |
| `"phylip"`, `"phylips"` | alignment of PHYLIP, interleaved and sequential | ✓ | ✓ |
| `"psiblast"` | alignment for PSI-BLAST | ✓ | ✓ |
| `"selex"` | alignment in the old format of HMMER | ✓ | ✓ |

[`HMMER.esl_reformat`](@ref) converts files between them. Where unaligned sequences are expected, a file with an alignment works too: its gaps are removed.

The alphabet, which can be protein, DNA or RNA, is also guessed from the residues. This may fail with small or strange files. Then assert it: with `abc=HMMER.AMINO`, `HMMER.DNA` or `HMMER.RNA` or, in the functions named like the programs, with `amino=true`, `dna=true` or `rna=true`.

Files can be compressed with gzip, and can be replaced by streams or `"-"`; see [Large searches](@ref) and [Standard input and streams](@ref).

## Sequences: FASTA

Each sequence has a line with `>`, its name up to the first space, and an optional description. The next lines have the residues. There is no standard place for an accession. If you need accessions in the results, use them as the names.

```
>HBB_HUMAN Human beta hemoglobin.
VHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPKV
KAHGKKVLGAFSDGLAHLDNLKGTFATLSELHCDKLHVDPENFRLLGNVLVCVLAHHFGK
```

## Alignments: Stockholm

This is the recommended format for alignments, and that of Pfam, Rfam and Dfam. It can have annotation, and a file can have many alignments. Most other formats can be converted to a simple Stockholm file by adding a first line, `# STOCKHOLM 1.0`, and a last line, `//`:

```
# STOCKHOLM 1.0
#=GF ID   toy
#=GF DE   A toy alignment
#=GS seq1 DE The first sequence
seq1         ACDEF...GHIKL
seq2         ACDEF...GHIKL
#=GR seq2 PP *****...*****
seq3         ---EFmnrGHIK-
#=GC SS_cons HHHHH...CCCCC
#=GC RF      xxxxx...xxxxx
//
```

Each line has a name and the aligned sequence. Gaps are `-`, `.`, `_` or `~`. A long alignment can be divided into blocks, separated by empty lines, with all the sequences in the same order. Other lines that start with `#` are comments.

There are four types of annotation:

- `#=GF <tag> <text>`: about the alignment;
- `#=GS <sequence> <tag> <text>`: about a sequence;
- `#=GC <tag> <symbols>`: about columns, with a symbol for each one;
- `#=GR <sequence> <tag> <symbols>`: about the residues of a sequence, with a symbol for each column.

Any tag is allowed. These have a meaning here, and go to fields of the [`HMMER.MSA`](@ref):

| Tag | Meaning | Field |
|:----|:--------|:------|
| `#=GF ID` | name of the alignment, in one word, which will be that of its profile | `name` |
| `#=GF AC` | accession, in one word | `acc` |
| `#=GF DE` | description | `desc` |
| `#=GF AU` | author | `author` |
| `#=GF GA`, `NC`, `TC` | gathering, noise and trusted thresholds: two scores in bits, for sequences and for domains | `cutoffs` |
| `#=GS WT` | weight of the sequence; all the sequences must have it, or none | `weights` |
| `#=GS AC`, `DE` | accession and description of the sequence | `sqacc`, `sqdesc` |
| `#=GC RF` | reference columns. Any symbol that is not a gap marks a column, which is a position of the model with [`columns=:hand`](@ref "3. Positions of the model") | `rf` |
| `#=GC MM` | `m` marks the [masked](@ref "Mask positions") columns | `mm` |
| `#=GC SS_cons`, `SA_cons` | consensus of the secondary structure, in DSSP codes, and of the surface accessibility, from `0` to `9` | `ss_cons`, `sa_cons` |
| `#=GC PP_cons` | average probability that the residues of the column are in the right place | `pp_cons` |
| `#=GR SS`, `SA`, `PP` | the same, for each residue | `ss`, `sa`, `pp` |

In `PP`, `0` is a probability below 5%, `1` is from 5% to 15%, and so on up to `9`, from 85% to 95%, and `*`, above 95%.

## Alignments: A2M

A2M looks like aligned FASTA, but distinguishes two kinds of columns, as profiles do. In **consensus columns**, residues are in upper case and gaps are `-`. In **insert columns**, residues are in lower case, and gaps are not written. So the sequences can have different lengths, but all have the same number of upper case letters and `-`. The alignment above is:

```@example
using HMMER: HMMER #hide
msa = HMMER.MSA(["ACDEF...GHIKL", "ACDEF...GHIKL", "---EFmnrGHIK-"], ["seq1", "seq2", "seq3"]) #hide
msa.rf = Vector{UInt8}("xxxxx...xxxxx") #hide
HMMER.write_msa(stdout, msa, "a2m") #hide
```

The consensus columns are those of the reference annotation (`rf`). Without it, they are the columns where at least half of the sequences have a residue, ignoring fragments.

## Files of profiles

HMMER saves profiles in a text format, described here because other programs read and write it. In Julia, [`HMMER.read_hmm`](@ref), [`HMMER.read_hmms`](@ref) and [`HMMER.HMMReader`](@ref) read it, and [`HMMER.write_hmm`](@ref) writes it. All the versions of the format are read: those of HMMER3, from `3/a` to the current one, `3/f`; the binary one; and that of HMMER2.

```@example
using HMMER: HMMER #hide
globins = HMMER.build(HMMER.read_msa(joinpath(pkgdir(HMMER), "test", "data", "globins4.sto")); name="globins4") #hide
lines = split(sprint(HMMER.write_hmm, globins), '\n') #hide
shorten(line) = length(line) <= 100 ? line : string(line[1:60], "  ...", line[181:end]) #hide
foreach(println ∘ shorten, [lines[1:27]; "  ..."; lines[end-4:end-1]]) #hide
```

A file can have any number of profiles, each one from the line `HMMER3/f` to the line `//`. The fields are separated by spaces.

### Header

Each line has a tag and its value. The tags `NAME`, `LENG` and `ALPH` are mandatory.

| Tag | Meaning | Field of `ProfileHMM` |
|:----|:--------|:----------------------|
| `NAME` | name, in one word | `name` |
| `ACC` | accession, in one word | `acc` |
| `DESC` | description | `desc` |
| `LENG` | length: number of positions | `M`, or `length(hmm)` |
| `MAXL` | upper bound on the length of a hit, for DNA | `max_length` |
| `ALPH` | alphabet: `amino`, `DNA` or `RNA` | `abc` |
| `RF`, `MM`, `CONS`, `CS`, `MAP` | `yes` if there is reference annotation, a mask, a consensus, secondary structure, and the column of the alignment for each position | `rf`, `mm`, `consensus`, `cs`, `map` |
| `DATE` | when it was built | `date` |
| `COM` | commands that made it | `comlog` |
| `NSEQ` | number of sequences of the alignment | `nseq` |
| `EFFN` | effective number of sequences | `eff_nseq` |
| `CKSUM` | checksum of the alignment | `checksum` |
| `GA`, `TC`, `NC` | gathering, trusted and noise thresholds | `ga`, `tc`, `nc` |
| `STATS LOCAL` | location and slope of the distributions of `MSV`, `VITERBI` and `FORWARD` scores | `evparam` |

### Model

After the line `HMM` and another with the names of the transitions, there are three lines for each position. Probabilities are written as minus their natural logarithm, and `*` is a probability of zero.

1. The number of the position, and the probabilities of the residues in the match state, in alphabetical order. Then, its `MAP`, `CONS`, `RF`, `MM` and `CS`, or `-` if there is no such annotation.
2. The probabilities of the residues in the insert state.
3. The probabilities of the transitions: M→M, M→I, M→D, I→M, I→I, D→M, D→D.

Before the first position, there is an optional line `COMPO`, the average composition of the match states (the field `composition`), and the insert and transition lines of the beginning of the model, position 0.

### Binary files

[`HMMER.hmmpress`](@ref) makes four binary files, with the extensions `.h3m`, `.h3i`, `.h3f` and `.h3p`. They are the same as those of the original program. The first one has complete profiles, which [`HMMER.read_hmms`](@ref) also reads.

## Score matrices

The option `mxfile` takes a file with a score matrix, in the format of BLAST. NCBI has [many of them](https://ftp.ncbi.nlm.nih.gov/blast/matrices/).

```
# My score matrix
   A  T  G  C
A  1 -3 -3 -3
T -3  1 -3 -3
G -3 -3  1 -3
C -3 -3 -3  1
```

- What follows a `#` is a comment.
- The first line has the residues of the columns. All those of the alphabet must be there, in any order, and there can be others, such as `B` or `X`, which are ignored.
- Each of the next lines is a row, in the same order as the columns. It can start with its residue. Scores are integers.
- At least one score must be positive, and the average score of random residues must be negative.

## Sequences for the daemon

The format `"hmmpgmd"` is that of the search daemon of HMMER. The daemon is not part of this package, but [`HMMER.esl_reformat`](@ref) can write its files. Sequences are named by numbers, and their names are in another file, with the extension `.map`.
