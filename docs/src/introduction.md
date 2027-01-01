# Introduction

Most proteins are made of domains that belong to a limited number of families. The sequences of a family, aligned, show a pattern: some positions are almost always the same residue, others accept a few similar ones, others vary freely, and insertions and deletions happen in some places more than in others. HMMER describes this pattern with a probabilistic model, a **profile hidden Markov model**, or **profile** for short, and uses it to find and align other members of the family. The same works for families of DNA and RNA elements.

## Profiles

Tools such as BLAST compare two sequences with a score matrix, such as BLOSUM62, where a substitution has the same score anywhere in the sequence. A profile has its own scores for each position. It knows that a given cysteine is essential, and that a loop can have any length.

A profile has a sequence of positions, usually one for each column of the alignment where most sequences have a residue. Each position ``k`` has three states:

- a **match** state ``M_k``, with the probability of each residue at that position;
- an **insert** state ``I_k``, for residues between positions ``k`` and ``k+1``;
- a **delete** state ``D_k``, for sequences that lack the position.

The transitions between states also have probabilities, which are the costs of starting and extending insertions and deletions at that place. A path through the states is an alignment of a sequence to the profile. In this package, these numbers are the fields of a [`HMMER.ProfileHMM`](@ref).

Since everything is a probability, there is a principled way to estimate the many parameters from an alignment, even if it has few sequences; see [Building profiles](@ref). A. Krogh, D. Haussler and coworkers introduced these models in the 1990s, adapting methods of speech recognition [^Krogh94]. The book *Biological Sequence Analysis* [^Durbin98] explains the theory.

## What it is used for

- **Finding distant homologs.** Build a profile of a family from an alignment, and search a database of sequences: [Searching with a profile](@ref).
- **Searching with a single sequence**, when there is no alignment, once or iteratively: [Searching with a sequence](@ref).
- **Annotating the domains of proteins**, with a database of profiles such as Pfam: [Annotating the domains of a sequence](@ref).
- **Making large alignments** from a small one of good quality, as Pfam does: [Aligning sequences to a profile](@ref).
- **Finding DNA elements**, such as transposons, in genomes: [Searching DNA](@ref).

## All alignments count, not only the best one

Most tools look for the best alignment of two sequences, and score it. But alignments are uncertain, and more so for distant sequences. HMMER considers all possible alignments, each one with its probability. This has several consequences:

- **Scores are of sequences, not of alignments.** The score of a sequence adds up the probabilities of all its alignments to the profile, with the Forward algorithm. This is more sensitive than the score of the best alignment.
- **Alignments have a confidence.** Each aligned residue comes with the probability that it is in the right place. You can, for example, ignore the unreliable columns in a phylogenetic analysis.
- **E-values come from another theory.** Those of BLAST are for scores of the best alignment. Those of HMMER rely on a conjecture about scores that add up all alignments, supported by simulations [^Eddy08].

This takes more computation. HMMER is fast because quick filters first discard most of the sequences [^Eddy11]; see [The search pipeline](@ref).

## Limitations

- Alignments to the profile are always **local**: they can cover only a part of the profile and of the sequence. There is no option to force complete ones.
- Positions are independent. Profiles can't describe correlations between them, such as those of the base pairs of structured RNAs. For these, use [Infernal](http://eddylab.org/infernal/), which is in Julia as [Infernal.jl](https://github.com/cossio/Infernal.jl).
- There is no model of the phylogeny of the sequences. Instead, similar sequences get lower weights.
- There are no translated searches, of proteins against DNA. Translate the DNA in its six frames before the search.
- A profile can't be compared to another profile.

[^Krogh94]: A. Krogh, M. Brown, I. S. Mian, K. Sjölander and D. Haussler. Hidden Markov models in computational biology: applications to protein modeling. *J. Mol. Biol.* 235, 1501–1531 (1994).
[^Durbin98]: R. Durbin, S. R. Eddy, A. Krogh and G. J. Mitchison. *Biological Sequence Analysis: Probabilistic Models of Proteins and Nucleic Acids*. Cambridge University Press (1998).
[^Eddy08]: S. R. Eddy. A probabilistic model of local sequence alignment that simplifies statistical significance estimation. *PLOS Comput. Biol.* 4, e1000069 (2008).
[^Eddy11]: S. R. Eddy. Accelerated profile HMM searches. *PLOS Comput. Biol.* 7, e1002195 (2011).
