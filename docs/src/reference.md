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
nhmmer
nhmmscan
hmmfetch
hmmalign
hmmemit
hmmconvert
hmmstat
hmmlogo
hmmsim
alimask
```

## Easel miniapps

```@docs
esl_reformat
```

## Profile HMMs

```@docs
ProfileHMM
build
BuildResult
read_score_matrix
read_hmm
read_hmms
HMMReader
fetch_hmm
fetch_hmms
index_hmms
write_hmm
emit
emit_alignment
consensus
model_statistics
logo
simulate_scores
SimulatedScores
fit_scores
```

## Searches

```@docs
search
search_iteratively
SearchRound
scan
press
PressedDatabase
SearchResult
Hit
Domain
Alignment
write_results
write_target_table
write_domain_table
write_pfam_table
```

## Searches of DNA

```@docs
search_dna
scan_dna
DNASearchResult
write_dfam_table
write_alignment_scores
alignment_scores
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
mask
match_columns
unaligned_sequences
```

## Errors

```@docs
HMMERError
```
