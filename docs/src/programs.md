# From the command line to Julia

Each program of HMMER has a function with its name, and another that does the same with Julia objects. The first reads the input files, calls the second, and writes what it returns in the formats of HMMER.

| Program | What it does | With Julia objects |
|:--------|:-------------|:-------------------|
| [`HMMER.hmmbuild`](@ref) | build profiles from alignments | [`HMMER.build`](@ref) |
| [`HMMER.hmmsearch`](@ref) | search protein sequences with profiles | [`HMMER.search`](@ref) |
| [`HMMER.hmmscan`](@ref) | search a database of profiles with protein sequences | [`HMMER.scan`](@ref) |
| [`HMMER.hmmpress`](@ref) | prepare a database for `hmmscan` and `nhmmscan` | [`HMMER.press`](@ref) |
| [`HMMER.phmmer`](@ref) | search protein sequences with single sequences | [`HMMER.search`](@ref) |
| [`HMMER.jackhmmer`](@ref) | the same, iteratively | [`HMMER.search_iteratively`](@ref) |
| [`HMMER.nhmmer`](@ref) | search DNA with profiles, alignments or sequences | [`HMMER.search_dna`](@ref) |
| [`HMMER.nhmmscan`](@ref) | search a database of DNA profiles with DNA sequences | [`HMMER.scan_dna`](@ref) |
| [`HMMER.hmmalign`](@ref) | align sequences to a profile | [`HMMER.align`](@ref) |
| [`HMMER.hmmfetch`](@ref) | get profiles from a file by name or accession | [`HMMER.fetch_hmm`](@ref), [`HMMER.fetch_hmms`](@ref), [`HMMER.index_hmms`](@ref) |
| [`HMMER.hmmstat`](@ref) | summarize the profiles of a file | [`HMMER.model_statistics`](@ref) |
| [`HMMER.hmmemit`](@ref) | sample sequences from a profile | [`HMMER.emit`](@ref), [`HMMER.emit_alignment`](@ref), [`HMMER.consensus`](@ref) |
| [`HMMER.hmmlogo`](@ref) | data to draw a logo | [`HMMER.logo`](@ref) |
| [`HMMER.hmmconvert`](@ref) | convert files of profiles between formats | [`HMMER.write_hmm`](@ref) |
| [`HMMER.hmmsim`](@ref) | distribution of scores of random sequences | [`HMMER.simulate_scores`](@ref), [`HMMER.fit_scores`](@ref) |
| [`HMMER.alimask`](@ref) | mask columns of an alignment | [`HMMER.mask`](@ref), [`HMMER.match_columns`](@ref) |
| [`HMMER.esl_reformat`](@ref) | convert files of sequences and alignments | [`HMMER.write_msa`](@ref), [`HMMER.write_fasta`](@ref), [`HMMER.unaligned_sequences`](@ref) |

## Arguments

Input files are positional arguments, in the same order as in the programs. Output files are not arguments: the functions write them to temporary files, and return their paths. For example, these do the same:

```
hmmbuild globins4.hmm globins4.sto
hmmsearch --tblout globins.tbl -E 1e-5 globins4.hmm globins45.fa > globins.out
```

```julia
model = HMMER.hmmbuild("globins4.sto")
hits = HMMER.hmmsearch(model.hmmout, "globins45.fa"; E=1e-5)
cp(model.hmmout, "globins4.hmm")
cp(hits.tblout, "globins.tbl")
cp(hits.o, "globins.out")
```

Options are keyword arguments:

| In the programs | In Julia |
|:----------------|:---------|
| `-E 1e-5`, `--incE 1e-3` | `E=1e-5`, `incE=1e-3` |
| `--cut_ga`, `--max` | `cut_ga=true`, `max=true` |
| `--mx BLOSUM45` | `mx="BLOSUM45"` |
| `--tblout <file>`, `-A <file>`, `-o <file>` | not options: these files are always written, and are the fields `tblout`, `A` and `o` of the result |
| `--x-no-lengthmodel` of `hmmsim` | `x_no_lengthmodel=true` |
| `--local` of `hmmemit`, `-2` of `hmmconvert` | `var"local"=true`, `var"2"=true`, as these are not valid names in Julia |
| `--cpu 4` | `cpu=4`; by default, all the threads of the session |

`-h` and `--mpi` don't exist. For help, use the one of Julia: `?HMMER.hmmsearch`.

The temporary files are deleted when Julia exits. Use `cp` or `mv` to keep them, and `rm` to delete them before, if you make many searches.

## Standard input and streams

Input files can be an open `IO`, or `"-"`, the standard input, where the programs take `-`. So a script can be part of a pipeline, and you can search what is in memory or comes from another process:

```julia
open(`zcat database.fa.gz`) do io
    HMMER.hmmsearch("globins4.hmm", io)
end
```

The exceptions are inputs that are read more than once, such as the sequences of `jackhmmer`, and the database of `hmmscan`, which has other files next to it.

## With files or with Julia objects?

Use the functions named like the programs to get the same files as with HMMER, for example to feed them to other tools, or to move an existing pipeline to Julia. Use the others in new code: there is nothing to parse, they return values of full precision, and options are checked. The functions for reports turn one into the other: [`HMMER.write_results`](@ref), [`HMMER.write_target_table`](@ref) and [`HMMER.write_domain_table`](@ref) write the result of a search as the programs do.

The options have the same names in both, except those of [`HMMER.build`](@ref). There, the options that exclude each other are values of a single one:

| `hmmbuild` | `HMMER.build` |
|:-----------|:--------------|
| `fast`, `hand` | `columns=:fast`, `:hand` |
| `wpb`, `wgsc`, `wblosum`, `wnone` | `weights=:pb`, `:gsc`, `:blosum`, `:none` |
| `eent`, `eclust`, `enone`, `eset=x` | `neff=:entropy`, `:clusters`, `:none`, `x` |
| `pnone`, `plaplace` | `prior=:none`, `:laplace` |

To process many records without keeping all the results in memory, give a function as the first argument. This is how the programs work: for example, `hmmsearch` is essentially

```julia
open("globins.out", "w") do io
    HMMER.search(HMMER.HMMReader("globins4.hmm"), "globins45.fa") do result
        HMMER.write_results(io, result)
    end
end
```
