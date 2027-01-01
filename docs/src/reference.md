# Reference

```@meta
CurrentModule = HMMER
```

```@docs
HMMER
```

## HMMER programs

These functions read files, and write their output to temporary files.

```@docs
hmmbuild
hmmsearch
hmmpress
hmmscan
phmmer
jackhmmer
hmmfetch
hmmalign
```

## Easel miniapps

```@docs
esl_reformat
```

## Profile HMMs

```@docs
ProfileHMM
build
read_hmm
read_hmms
fetch_hmm
HMMReader
write_hmm
```

## Searches

```@docs
search
search_iteratively
SearchRound
scan
SearchResult
Hit
Domain
Alignment
write_results
write_target_table
write_domain_table
write_pfam_table
```

## Sequences and alignments

```@docs
align
Sequence
MSA
Alphabet
read_sequences
SequenceReader
write_fasta
read_msa
read_msas
MSAReader
write_msa
```

## Errors

```@docs
HMMERError
```
