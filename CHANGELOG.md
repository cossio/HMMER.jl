# Changelog

All notable changes to this project will be documented in this file. The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## 2.0.0

HMMER.jl is now a port of HMMER 3.4 to Julia, instead of a wrapper of its binaries. Results are the same as those of the original programs, and it is at least as fast.

### Breaking changes

- `hmmbuild`, `hmmsearch`, `hmmfetch`, `hmmalign` and `esl_reformat` no longer start a process. The returned named tuples have the same output files as before, but not `process`, `stdout` and `stderr`; and the keyword argument `wait` is gone.
- If something fails they throw an exception, usually an `HMMERError`, instead of leaving a message in `stderr`.
- `hmmsearch` uses all the threads of the Julia session (`julia --threads`) unless `cpu` is given.
- These inputs that HMMER can read are not supported: NCBI BLAST databases, and FM-index files. Indices made by `hmmfetch --index` are ignored.

### Added

- Functions that work with Julia objects instead of files: `build`, `search`, `align`, `fetch_hmm`, and functions to read and write profiles, alignments and sequences.
- The programs `hmmemit`, `hmmconvert` (except to binary files), `hmmstat`, `hmmlogo`, `hmmsim` and `alimask`; and the corresponding functions for Julia objects: `emit`, `emit_alignment`, `consensus`, `model_statistics`, `logo`, `simulate_scores`, `mask` and `match_columns`.
- `hmmalign` has all the options of the original program, such as `mapali` and `trim`; and `hmmfetch` has `f` and `O`.
- HMM files of HMMER2 can be read and written, as well as all the versions of the format of HMMER3.
- `nhmmer` and `nhmmscan`, to search DNA sequences as long as chromosomes. `HMMER.search_dna` and `HMMER.scan_dna` do this with Julia objects.
- `build` also makes models of single sequences, from a score matrix, as `phmmer` does.
- `hmmbuild` has all the options of the original program, except `singlemx`, `mx` and `mxfile`. `build` has them too, in a more compact form.
- Inputs can be streams (`IO`) or `"-"`, the standard input.
- `phmmer` and `jackhmmer`, with all the options of the programs, except those for MPI. With Julia objects, `search` also takes sequences as queries, and `search_iteratively` does what `jackhmmer` does.
- `hmmpress` and `hmmscan`, to search a database of profiles with sequences. The files that `hmmpress` makes are interchangeable with those of HMMER. `HMMER.scan` does this with Julia objects.
- `hmmsearch` takes all the options of the program, and returns the output of `--pfamtblout`. `HMMER.search` takes those that change the results.

## 1.5.1

- [f3f6d92](https://github.com/cossio/HMMER.jl/commit/f3f6d92c177e44af10ad8358555950f672a4d495). Fix GSL dependency issue. See [this comment](https://github.com/JuliaPackaging/Yggdrasil/issues/5283#issuecomment-2887756631).

## 1.4.0

- Now using HMMER v3.4 (released on 2023-08-15), through `HMMER_jll`. HMMER v3.4 now supports Apple Silicon natively, so we are no longer using Rosetta.

## 1.3.1

- Remove unused `HMMER_jll` dependency.

## 1.3.0

- We are now using pre-compiled artifacts (see `compilation.md`) to provide the `hmmer` and `easel` binaries.
- Now using HMMER 3.3.2.
- Support macOS with Apple Silicon, through Rosetta.

## 1.2.0

- informat, outformat options of hmmalign.

## 1.1.0

- Remove type annotations.

## 1.0.0

- hmmfetch

## 0.1.0

- Register package.