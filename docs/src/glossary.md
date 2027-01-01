# Glossary

**Accession**: an identifier in a database, such as `PF00041`, besides the name. It usually changes less than the name.

**Alignment ensemble**: all the possible alignments of a sequence to a profile, each one with its probability. Scores, envelopes and the confidence of residues are sums over it.

**Bias, biased composition**: a composition of residues different from the usual one, or simple repeats, which give high scores without homology. The **bias filter** discards such sequences early; the **bias correction**, or null2, is subtracted from the final scores. See [Biased composition](@ref).

**Bit score**: the logarithm in base 2 of how much more probable a sequence is according to the profile than according to the null model. Each additional bit means twice as much.

**Calibration**: the fit of the parameters that turn the scores of a profile into P-values. See [Building profiles](@ref).

**Conditional E-value**: the E-value of a domain, given that the reported targets are true homologs. Compare *independent E-value*.

**Consensus**: the most probable residue at each position of a profile.

**Domain**: in the results, a region of a sequence that matches the profile. It usually corresponds to a structural domain, but one of these can also be found in several pieces.

**E-value**: the expected number of false positives with a score at least as good, in a search of this size. It is the P-value times the number of targets.

**Effective number of sequences**: how many independent sequences an alignment counts for, when a profile is built. See [5. Effective number of sequences](@ref).

**Envelope**: the region of a sequence with most of the probability of a domain. It is usually a little longer than the alignment.

**Forward algorithm**: the calculation of the total probability of all the alignments of a sequence to a profile. Together with the **Backward algorithm**, it gives the probability of each part of an alignment.

**Gathering threshold (GA)**: the scores from which sequences and domains belong to a family, chosen by the curators of databases such as Pfam. The **trusted** (TC) and **noise** (NC) cutoffs are the lowest score of the members and the highest of the others.

**Glocal alignment**: an alignment of the complete profile to a part of the sequence. Searches don't do this: theirs are **local**, of a part of the profile to a part of the sequence.

**Inclusion threshold**: what a hit or domain must satisfy to be considered a true match. Compare *reporting threshold*. See [Thresholds](@ref).

**Independent E-value**: the E-value that the target would have if a domain were its only one.

**Match, insert and delete states**: the three states of each position of a profile. See [Profiles](@ref).

**Maximum expected accuracy**: how alignments are chosen: the one with the highest sum of the probabilities of its aligned residues.

**MSV, SSV**: the algorithms of the first filter, for alignments without gaps. See [MSV filter](@ref).

**Null model**: the model of a sequence that is not homologous, with independent residues.

**P-value**: the probability that a sequence that is not homologous has a score at least as good.

**Posterior probability**: here, the probability that a residue is aligned to the right position, given the profile and the sequence. Lines `PP` show it.

**Pressed database**: a file of profiles that [`HMMER.hmmpress`](@ref) has prepared for `hmmscan`.

**Profile, profile HMM**: a probabilistic model of a family of sequences, with probabilities of residues, insertions and deletions for each position.

**Query and target**: what is searched with, and what is searched. The number of targets sets the E-values.

**Relative entropy**: a measure, in bits, of how different the residues at a position are from the background. It is the average score of the position.

**Reporting threshold**: what a hit or domain must satisfy to be in the results.

**Seed alignment**: a small alignment of good quality, from which a profile is built. The **full alignment** has all the sequences found with it.

**Viterbi algorithm**: the calculation of the most probable alignment of a sequence to a profile.
