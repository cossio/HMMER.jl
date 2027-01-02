# # Working with profiles
#
# This page shows what can be done with a profile, besides searching.

using HMMER: HMMER
tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name)

fn3 = HMMER.build(HMMER.read_msa(tutorial_file("fn3.sto")))

# ## Parameters
#
# A [`HMMER.ProfileHMM`](@ref) has its probabilities as matrices. Column `k + 1` is position `k` of the model. For
# example, these are the three most probable residues at position 22:

residues = "ACDEFGHIKLMNPQRSTVWY"
probabilities = fn3.match[:, 22 + 1]
[residues[a] => probabilities[a] for a in partialsortperm(probabilities, 1:3; rev = true)]

# and the probabilities of the transitions from there, in the order M→M, M→I, M→D, I→M, I→I, D→M, D→D, where M is a match, I an
# insertion and D a deletion:

fn3.transitions[:, 22 + 1]

# ## Consensus
#
# [`HMMER.consensus`](@ref) gives the most probable residue of each position. With `minu`, those with a lower probability
# are in lower case:

String(HMMER.consensus(fn3; minu = 0.5))

# ## Statistics
#
# [`HMMER.model_statistics`](@ref) has the numbers that `hmmstat` prints, all in bits:

HMMER.model_statistics(fn3)

# - `relent` is the mean relative entropy of the positions. It is the score to expect from each aligned residue.
#   `build` chooses the effective number of sequences to get a given value.
# - `info` is the mean information content, a slightly different calculation.
# - `position_relent` is like `relent`, but takes insertions and deletions into account.
# - `composition_kld` measures how different the average composition of the model is from that of typical proteins. Models with a large value, such as
#   those rich in cysteine, give more false positives and slower searches.
#
# ## Logos
#
# [`HMMER.logo`](@ref) computes the data to draw a logo, where the height of each position is its relative entropy, divided among the residues. It doesn't draw
# it: use any plotting package. These are the four most conserved positions, with their most probable residue:

logo = HMMER.logo(fn3)
best = partialsortperm(logo.relent, 1:4; rev = true)
[(; position = k, residue = residues[argmax(logo.heights[:, k])], bits = logo.relent[k]) for k in best]

# ## Sample sequences
#
# A profile is a probabilistic model, so it can generate sequences of the family. [`HMMER.emit`](@ref) samples
# them, and [`HMMER.emit_alignment`](@ref) also aligns them:

HMMER.write_msa(stdout, HMMER.emit_alignment(fn3, 4; seed = 1), "afa")

# By default, a sequence goes through the whole model. With `profile=true`, it can have only a part of
# it, and random residues around, like the sequences that searches look for. Set `seed` to get the same sequences each time.
#
# ## Check the E-values
#
# [`HMMER.simulate_scores`](@ref) scores random sequences, to check if the E-values of a model can be trusted. The distribution of scores depends on
# parameters that `build` fits, in the field `evparam`. For scores of the Forward algorithm, which are those of the
# results, the last two are the location ``\tau`` and the slope ``\lambda`` of an exponential tail, ``P(\text{score} > x) = e^{-\lambda(x - \tau)}``:

scores = HMMER.simulate_scores(fn3; algorithm = :forward, n = 10_000, seed = 1)
τ, λ = fn3.evparam[5:6]
threshold = τ - log(0.001) / λ
count(>(threshold), scores) / length(scores)

# About 0.001 of the random sequences should have P-values below 0.001, and this is so. [`HMMER.fit_scores`](@ref) fits
# the best 2% of these scores. Their distribution starts at another location, so convert it to compare the parameters with ``\tau`` and ``\lambda``:

fit = HMMER.fit_scores(scores; tail = 0.02)
(fit.location + log(0.02) / fit.slope, fit.slope), (τ, λ)

# [`HMMER.hmmsim`](@ref) does this for a file of profiles.
#
# ## Mask positions
#
# Some regions give spurious hits, for example simple repeats. [`HMMER.mask`](@ref) marks columns of the alignment so that the profile
# has the background probabilities there, and these positions don't contribute to the score. The ranges are columns of the alignment or, with `model=true`, positions of
# the profile:

msa = HMMER.read_msa(tutorial_file("fn3.sto"))
masked = HMMER.build(HMMER.mask(msa, [1:10]; model = true))
String(HMMER.consensus(masked))

# [`HMMER.match_columns`](@ref) gives the column of the alignment that corresponds to each position of the profile:

HMMER.match_columns(msa)[1:10]

# ## Convert files
#
# [`HMMER.hmmconvert`](@ref) converts files of profiles, such as old ones of HMMER2, to the current format, or from it to an older one. With Julia objects,
# [`HMMER.write_hmm`](@ref) has the options `format` and `binary`. Profiles converted from HMMER2 work, but
# it is better to build them again from their alignments.

old = HMMER.hmmconvert(tutorial_file(joinpath("testsuite", "20aa.h2.hmm")))
first(eachline(old.o))
