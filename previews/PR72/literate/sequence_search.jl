# # Searching with a sequence
#
# Without an alignment, a single protein sequence can be the query. The profile is then made from the sequence and
# a score matrix, BLOSUM62 by default.

using HMMER: HMMER
tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name);

# ## One search: `phmmer`
#
# [`HMMER.phmmer`](@ref) searches a file of protein sequences with each sequence of another file, like BLASTP. With Julia
# objects, give a [`HMMER.Sequence`](@ref) to [`HMMER.search`](@ref) instead of a profile:

query = only(HMMER.read_sequences(tutorial_file("HBB_HUMAN")))
result = HMMER.search(query, tutorial_file("globins45.fa"))
first(result, 5)

# The results are read as those of [a search with a profile](@ref "Searching with a profile"). The consensus line of alignments is the query
# itself:

only(result[1].domains).alignment

# The options are those of a search with a profile, and some about the scores: `mx` is the name of the score
# matrix, and `popen` and `pextend` are the probabilities of opening and of extending a gap. PAM30 is for very similar
# sequences, for example:

result = HMMER.search(query, tutorial_file("globins45.fa"); mx = "PAM30")
first(result, 3)

# `mxfile` takes the path of a file with another matrix, in the [format of BLAST](@ref "Score matrices").
#
# ## Iterative search: `jackhmmer`
#
# [`HMMER.jackhmmer`](@ref) repeats the search, like PSI-BLAST. The significant hits of each round are
# aligned to the query, and a profile of the alignment makes the next search, which can find more distant homologs. This goes on until
# there are no new hits, or for `N` rounds, 5 by default. The function for Julia objects is
# [`HMMER.search_iteratively`](@ref), which returns a vector of rounds:

rounds = HMMER.search_iteratively(query, tutorial_file("globins45.fa"))

# Here the first round already finds all the sequences, and so the second one is the last. Each
# [`HMMER.SearchRound`](@ref) has the profile that was used, the hits, and their alignment to the query:

last(rounds).hmm

#-

last(rounds).msa

# Some things to know:
#
# - The query is always in the alignment, even if it is not in the database. If it is there, it will usually
#   appear twice, which does no harm, as similar sequences get lower weights.
# - The positions of all the profiles are those of the query: position `k` is its residue `k`.
# - An error in one round carries over to the next ones: a false positive brings in its own relatives. The inclusion thresholds
#   `incE` and `incdomE` are therefore more strict than in other searches, 0.001. Look
#   at the hits close to the threshold before trusting the last round.
#
# The scores of the profile of the second round are better than those of the single sequence:

[(; round.iteration, lowest_score = minimum(hit -> hit.score, round.result)) for round in rounds]

# The report of `jackhmmer` has the results of all rounds. It marks with `+` the sequences that are new in a round, and with `-`
# those that are no longer significant:

report = HMMER.jackhmmer(tutorial_file("HBB_HUMAN"), tutorial_file("globins45.fa"))
foreach(println, Iterators.filter(startswith("@@"), eachline(report.o)))

# To keep the profile and the alignment of each round, give the start of their paths with the options `chkhmm` and `chkali`.
#
# For DNA, `phmmer` and `jackhmmer` don't work. [`HMMER.nhmmer`](@ref) takes single sequences too; see [Searching DNA](@ref).
