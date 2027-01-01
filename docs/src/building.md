# Building profiles

[`HMMER.build`](@ref) and [`HMMER.hmmbuild`](@ref) turn a multiple alignment into a profile in these steps. The names of options below are those of `HMMER.build`; see [the table](@ref "With files or with Julia objects?") for those of `hmmbuild`. The defaults are good for most families.

## 1. Relative weights of the sequences

Alignments usually have groups of very similar sequences, which would dominate the profile. So each sequence gets a weight, lower if it is similar to others. The weights add up to the number of sequences. `weights` chooses the method:

- `:pb` (the default): position-based weights. A residue gives more weight if fewer sequences have it at that column.
- `:gsc`: from a tree of the sequences.
- `:blosum`: sequences with at least `wid=0.62` of identity are in a cluster, and share its weight.
- `:none`: all the same.

## 2. Fragments

A sequence with a length of at most half that of the alignment (`fragthresh=0.5`) is taken as a fragment. The gaps at its ends are missing data, not deletions.

## 3. Positions of the model

Some columns of the alignment become positions of the model, its match states. Residues in the others are insertions. With `columns=:fast`, the default, they are the columns where at least half of the sequences, taking the weights into account, have a residue (`symfrac=0.5`). With `columns=:hand`, they are those marked in the reference annotation, the line `#=GC RF` of a Stockholm file.

[`HMMER.match_columns`](@ref) tells which columns are chosen, and the field `map` of the profile has them.

Columns marked with `m` in the line `#=GC MM`, or by [`HMMER.mask`](@ref), are masked: they are positions of the model, but their residues are ignored.

## 4. Counts

Each sequence of the alignment is a path through the states of the model. The residues at each position and the transitions are counted with the weight of the sequence.

## 5. Effective number of sequences

The number of sequences says how much to trust the counts, compared to what is known of proteins in general. But the sequences of a family are related and not independent. If they counted in full, the model would be too specific, and miss distant homologs. So the counts are scaled to an effective number of sequences, which is often much lower than the real one, and can even be less than 1.

By default, with `neff=:entropy`, this number is such that the mean relative entropy of the positions, which is their expected score, has a given value, `ere`: 0.59 bits for proteins and 0.62 bits for nucleic acids. Short models need more to get significant scores, and it is raised so that their total is about `esigma=45` bits. Other values of `neff` are `:clusters`, the number of clusters with an identity of `eid=0.62`; `:none`, the real number of sequences; or any number.

## 6. Probabilities

The counts are combined with a prior, which knows what the columns of alignments look like. It is a mixture of Dirichlet distributions for residues at match states and, for proteins, its components resemble the typical kinds of positions, such as hydrophobic or charged ones. This gives reasonable probabilities even with one or two sequences. `prior=:laplace` adds 1 to each count instead, and `prior=:none` uses the observed frequencies, so that residues that were not seen are impossible.

## 7. Annotation

The name, accession, description and score thresholds of the alignment go to the profile, and so do its lines of reference annotation, secondary structure and mask. The consensus is the most probable residue of each position, in upper case if its probability is at least 0.5 for proteins, or 0.9 for nucleic acids.

## 8. Calibration

Scores become P-values with the help of a few parameters that depend on the model. They are fitted to the scores of random sequences:

- The best scores, those of the MSV and Viterbi algorithms, follow a Gumbel distribution, with a location ``\mu``.
- Large Forward scores follow an exponential distribution, with a location ``\tau``.

The slope ``\lambda`` is not fitted. It is ``\log 2`` in theory, for scores in bits, with a correction for short models. The random sequences are the same each time, as the generator of random numbers starts from `seed=42`, so that the results are reproducible.

Profiles of nucleic acids also get an upper bound on the length of their hits; see [Searching DNA](@ref).

## Profiles of single sequences

`HMMER.build` also takes a [`HMMER.Sequence`](@ref), as [`HMMER.phmmer`](@ref) does with its queries. The probabilities of the residues are then those implied by a score matrix, given the residue of the sequence at each position. All positions have the same probabilities of opening (`popen`) and extending (`pextend`) a gap. Steps 1 to 6 are not needed.

An alignment with a single sequence goes through all the steps, unless it is given to `hmmbuild` with `singlemx=true`.
