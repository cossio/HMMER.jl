# HMMER.jl

[![Documentation (stable)](https://img.shields.io/badge/docs-stable-blue.svg)](https://cossio.github.io/HMMER.jl/stable)
[![Documentation (dev)](https://img.shields.io/badge/docs-dev-blue.svg)](https://cossio.github.io/HMMER.jl/dev)

A Julia port of [HMMER](http://hmmer.org) 3.4, software to search and align biological sequences with profile hidden Markov models. It does not need the original programs: it gives the same results, to the last digit on x86-64 Linux, and is at least as fast.

There are two ways to use it:

- Functions with the names of the HMMER programs (`hmmbuild`, `hmmsearch`, `hmmpress`, `hmmscan`, `nhmmer`, `nhmmscan`, `makehmmerdb`, `hmmfetch`, `hmmalign`) and Easel miniapps (`esl_reformat`) read files, and write their output to temporary files whose paths they return. Keyword arguments are named like the command line arguments of the programs.
- `build`, `search`, `scan`, `search_dna`, `scan_dna` and `align` work with Julia objects, without files.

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

To search a large genome many times, make a database of it with `makehmmerdb` once, and give that to `nhmmer`.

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
