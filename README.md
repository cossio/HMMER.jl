# HMMER.jl

[![Documentation (stable)](https://img.shields.io/badge/docs-stable-blue.svg)](https://cossio.github.io/HMMER.jl/stable)
[![Documentation (dev)](https://img.shields.io/badge/docs-dev-blue.svg)](https://cossio.github.io/HMMER.jl/dev)
[![codecov](https://codecov.io/gh/cossio/HMMER.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/cossio/HMMER.jl)

A Julia port of [HMMER](http://hmmer.org) 3.4, software to search and align biological sequences with profile hidden Markov models. It does not need the original programs: it gives the same results, to the last digit on x86-64 Linux, and is at least as fast.

There are two ways to use it:

- With Julia objects: `build`, `search`, `search_iteratively`, `scan`, `search_dna`, `scan_dna`, `align` and [others](https://cossio.github.io/HMMER.jl/dev/reference/) take and return alignments, profiles, sequences and hits, without files.
- With files, like the original programs: functions with the names of the HMMER programs (`hmmbuild`, `hmmsearch`, `hmmalign` and [others](https://cossio.github.io/HMMER.jl/dev/programs/)) and Easel miniapps (`esl_reformat`) read files, and write their output to temporary files whose paths they return. Keyword arguments are named like the command line arguments of the programs.

The second are a layer over the first: they read the files, call the function for Julia objects, and write what it returns in the formats of HMMER. So both give the same results.

## Installation

This package is registered. Install with:

```julia
import Pkg
Pkg.add("HMMER")
```

## Examples

### With Julia objects

```julia
using HMMER: HMMER, MSA, Sequence

msa = MSA(["ACDEFGHIK", "ACDEYGHIK"], ["seq1", "seq2"]; name="toy_profile")
hmm = HMMER.build(msa)

targets = [Sequence("match", "ACDEFGHIK"), Sequence("nonmatch", "TTTTTTTTT")]
for hit in HMMER.search(hmm, targets), domain in hit.domains
    println(hit.name, ": E-value ", hit.evalue)
    display(domain.alignment)
end

aligned = HMMER.align(hmm, targets)
```

Use `HMMER.read_hmm`, `HMMER.read_msa` and `HMMER.read_sequences` to read files. `HMMER.search` also takes the path of a sequence file. Start Julia with several threads to search in parallel.

A single sequence can also be the query, as in `phmmer`, and `HMMER.search_iteratively` makes a better model from the hits of each round, as `jackhmmer` does:

```julia
query = HMMER.read_sequences("query.fasta")[1]
hits = HMMER.search(query, "database.fasta")
rounds = HMMER.search_iteratively(query, "database.fasta"; N=3)
last(rounds).result # the hits of the last round
last(rounds).msa # their alignment to the query
```

### Build a profile and search a sequence database

```julia
using HMMER: HMMER, hmmbuild, hmmsearch

alignment = tempname()
write(
    alignment,
    """
    # STOCKHOLM 1.0
    seq1 ACDEFGHIK
    seq2 ACDEYGHIK
    //
    """,
)

model = hmmbuild(alignment; amino=true, n="toy_profile")

seqdb = tempname()
write(
    seqdb,
    """
    >match
    ACDEFGHIK
    >nonmatch
    TTTTTTTTT
    """,
)

hits = hmmsearch(model.hmmout, seqdb)

read(hits.tblout, String)
```

### Search a database of profiles with a sequence

```julia
using HMMER: hmmpress, hmmscan

hmmpress(model.hmmout) # once for each database of profiles

hits = hmmscan(model.hmmout, seqdb)

read(hits.tblout, String)
```

### Search DNA

```julia
using HMMER: nhmmer

query = tempname()
write(
    query,
    """
    # STOCKHOLM 1.0
    seq1 TTAGGTTGGTGCAAAAGTAATTGCGGTTTTTGCCATT
    seq2 TTAGGTTGGTGCAAACGTAATTGCGGTTTTTGCAATT
    //
    """,
)

genome = tempname()
write(genome, ">chromosome\n", "GATTACACCTGA"^20, "AATGGCAAAAACCGCAATTACTTTTGCACCAACCTAA", "CCTGAGATTACA"^20, "\n")

hits = nhmmer(query, genome) # in both strands

read(hits.tblout, String)
```

### Fetch a profile and align sequences to it

```julia
using HMMER: hmmbuild, hmmfetch, hmmalign

alignment = tempname()
write(
    alignment,
    """
    # STOCKHOLM 1.0
    seq1 AYV
    seq2 AFV
    //
    """,
)

model = hmmbuild(alignment; amino=true, n="toy_profile")
profile = hmmfetch(model.hmmout, "toy_profile")

seqfile = tempname()
write(
    seqfile,
    """
    >seq1
    AYV
    >seq2
    AFV
    """,
)

aligned = hmmalign(profile.o, seqfile; outformat="afa")

read(aligned.o, String)
```

### Convert an alignment to FASTA

```julia
using HMMER: esl_reformat

stockholm = tempname()
write(
    stockholm,
    """
    # STOCKHOLM 1.0
    seq1 ACDE
    seq2 AC-E
    //
    """,
)

fasta = esl_reformat("afa", stockholm)

read(fasta.o, String)
```

## License

HMMER.jl is distributed under the MIT license. It is derived from HMMER and Easel, by Sean Eddy and the HMMER development team, and other software: see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). If you use it for a publication, please [cite HMMER](http://hmmer.org).
