# HMMER.jl

A Julia port of [HMMER](http://hmmer.org) 3.4, software to search and align biological sequences with profile hidden Markov models. It does not need the original programs: it gives the same results, to the last digit on x86-64 Linux, and is at least as fast.

There are two ways to use it:

- Functions with the names of the HMMER programs (`hmmbuild`, `hmmsearch`, `hmmpress`, `hmmscan`, `phmmer`, `jackhmmer`, `hmmfetch`, `hmmalign`) and Easel miniapps (`esl_reformat`) read files, and write their output to temporary files whose paths they return. Keyword arguments are named like the command line arguments of the programs.
- `build`, `search`, `search_iteratively`, `scan` and `align` work with Julia objects, without files.

## Differences from the original programs

- Errors throw an exception, usually a [`HMMER.HMMERError`](@ref).
- Searches use all the threads of the Julia session, unless told otherwise.
- HMM files from HMMER2, NCBI BLAST databases, and FM-index files are not supported.
- On platforms other than x86-64 Linux, the last digit of a score can differ from what the original programs give there, since those depend on the platform.

## Installation

This package is registered. Install it with:

```julia
import Pkg
Pkg.add("HMMER")
```

## Contents

```@contents
Pages = ["literate/tutorial.md", "reference.md"]
Depth = 2
```

## Related packages

- [Rfam.jl](https://github.com/cossio/Rfam.jl)
- [Infernal.jl](https://github.com/cossio/Infernal.jl)
