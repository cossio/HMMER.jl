# HMMER.jl

A Julia port of [HMMER](http://hmmer.org) 3.4, software to search and align biological sequences with profile hidden Markov models. It does not need the original programs: it gives the same results, to the last digit on x86-64 Linux, and is at least as fast.

It can:

- build a profile from a multiple alignment of a family of proteins, DNA or RNA;
- search sequences for more members of the family, with a profile or with a single sequence;
- find the known domains of a sequence, with a database of profiles such as [Pfam](https://www.ebi.ac.uk/interpro/entry/pfam/);
- make multiple alignments of any number of sequences to a profile.

## Installation

This package is registered. Install it with:

```julia
import Pkg
Pkg.add("HMMER")
```

## Example

```@example
using HMMER: HMMER, MSA, Sequence

msa = MSA(["ACDEFGHIK", "ACDEYGHIK"], ["seq1", "seq2"]; name="toy_profile")
hmm = HMMER.build(msa)
sequences = [Sequence("match", "ACDEFGHIK"), Sequence("nonmatch", "TTTTTTTTT")]
result = HMMER.search(hmm, sequences)
```

## Two ways to use it

- **With Julia objects.** `build`, `search`, `search_iteratively`, `scan`, `search_dna`, `scan_dna`, `align` and others take and return profiles, sequences, hits and alignments, without files.
- **With files, like the original programs.** Functions with the names of the HMMER programs (`hmmbuild`, `hmmsearch`, `hmmscan`, `hmmalign` and [others](programs.md)) and Easel miniapps (`esl_reformat`) read files, and write their output to temporary files whose paths they return. Keyword arguments are named like the command line arguments of the programs.

The functions with files are a layer over those with Julia objects, so both give the same results. [From the command line to Julia](@ref) has the function for Julia objects that corresponds to each program.

No names are exported. Write them with the name of the package, such as `HMMER.build`, or import those that you need: `using HMMER: build, search`.

## Contents of this manual

- The [Introduction](@ref) explains what profiles are, and how HMMER differs from other tools.
- The tutorials show each kind of search with real files. Start with [Getting started](@ref).
- If you know the programs, see [From the command line to Julia](@ref).
- The manual explains what happens inside, [Building profiles](@ref) and [The search pipeline](@ref), the [Output tables](@ref), the [File formats](@ref), and how to do [Large searches](@ref).
- The [Glossary](@ref) defines the terms, and the [Reference](@ref) has all the functions with all their options.

## Differences from the original programs

- Errors throw an exception, usually a [`HMMER.HMMERError`](@ref).
- Searches use all the threads of the Julia session, unless told otherwise.
- The search daemon (`hmmpgmd`), `makehmmerdb` and the options for MPI are not included.
- NCBI BLAST databases and FM-index files are not supported.
- On platforms other than x86-64 Linux, the last digit of a score can differ from what the original programs give there, since those depend on the platform.

## Credits and citation

The algorithms and the original programs are the work of Sean R. Eddy and the HMMER development team. This manual follows the [HMMER User's Guide](http://eddylab.org/software/hmmer/Userguide.pdf), by the same authors, and adapts parts of it to this package. Both are distributed under the BSD three-clause license, which is in [THIRD\_PARTY\_NOTICES.md](https://github.com/cossio/HMMER.jl/blob/main/THIRD_PARTY_NOTICES.md).

If you use HMMER.jl for a publication, please cite HMMER: its web site, [hmmer.org](http://hmmer.org), with the version, 3.4, or this article:

> S. R. Eddy. Accelerated profile HMM searches. *PLOS Computational Biology* 7, e1002195 (2011). [doi:10.1371/journal.pcbi.1002195](https://doi.org/10.1371/journal.pcbi.1002195)

Report problems with this package in [its issues](https://github.com/cossio/HMMER.jl/issues), and not to the authors of HMMER.

## Related packages

- [Rfam.jl](https://github.com/cossio/Rfam.jl)
- [Infernal.jl](https://github.com/cossio/Infernal.jl)
