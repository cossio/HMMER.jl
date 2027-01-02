# # Searching with a profile
#
# This page explains how to build a profile from an alignment, search sequences with it, and read the
# results. Most of it applies to all the kinds of searches.

using HMMER: HMMER
tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name);

# ## Build the profile
#
# The alignment `globins4.sto` is in Stockholm format:

print(read(tutorial_file("globins4.sto"), String))

# [`HMMER.hmmbuild`](@ref) builds a profile from it, and prints a line about it in its report:

model = HMMER.hmmbuild(tutorial_file("globins4.sto"))
foreach(println, Iterators.filter(!startswith("# "), eachline(model.o)))

# The alignment has 4 sequences (`nseq`) and 171 columns (`alen`). The model has 149 consensus positions (`mlen`),
# so the other 22 columns, where most sequences have a gap, are insertions. The four
# sequences are similar, so they count as 0.96 independent ones (`eff_nseq`). The
# average score of a position, its relative entropy, is 0.589 bits (`re/pos`).
# [Building profiles](@ref) explains these steps.
#
# A file with several alignments, such as the seed alignments of Pfam, gives a file with as many profiles.
# They are named after the alignments, or after the file if there is only one and it has no name.
#
# ## Search sequences
#
# For files, there is [`HMMER.hmmsearch`](@ref). Here we use [`HMMER.search`](@ref), which returns the hits;
# [`HMMER.write_results`](@ref) prints them in the format of `hmmsearch`:

globins = HMMER.read_hmm(model.hmmout)
result = HMMER.search(globins, tutorial_file("globins45.fa"))
foreach(println, first(eachline(IOBuffer(sprint(HMMER.write_results, result))), 12))

# Each line is a sequence, with the most significant ones first. The columns, and the fields of a
# [`HMMER.Hit`](@ref) with the same values, are:
#
# - **E-value** (`evalue`): how many sequences that are not homologous would be expected to score
#   this well or better in a search of this size. This is the number to look at. Sequences
#   with E-values below 0.001 or so are usually homologous.
# - **score** (`score`): the score of the whole sequence, in bits. It is the logarithm in base 2 of how much more
#   probable the sequence is according to the profile than according to a model of random sequences. It does
#   not depend on the number of sequences, whereas the E-value is proportional to it.
# - **bias** (`bias`): the correction for biased composition, already subtracted from the score. It
#   matters only if it is of the same order as the score. Then the hit
#   may be spurious, as the correction can be too small, or sometimes too large. `nonull2=true` turns it off.
# - The same numbers for the **best domain**, as if the sequence had no other.
# - **exp** (`expected_domains`) and **N** (`length(domains)`): the expected number of domains, an average over all
#   alignments, and the number of them that were finally identified. They should be similar. If they
#   are not, the sequence may be very repetitive.

hit = first(result)
(; hit.name, hit.evalue, hit.score, hit.bias, hit.expected_domains)

# By default, sequences with E-values up to 10 are reported. These include about 10 false positives, so that you can see where
# the noise starts. The ones to trust are marked as `included`; see [Thresholds](@ref).
#
# The score of the sequence and that of its only domain differ a little in this example. The score of the
# sequence adds up all its possible alignments to the profile, and that of the domain only those within its limits.
#
# ## Sequences with several domains
#
# The Sevenless protein has several fibronectin type III domains:

fn3 = HMMER.build(HMMER.read_msa(tutorial_file("fn3.sto")))
sevenless = HMMER.read_sequences(tutorial_file("7LESS_DROME"))
result = HMMER.search(fn3, sevenless)
HMMER.write_results(stdout, result; noali = true)

# The score of the sequence adds up those of the domains. So a sequence can be significant because it has
# several weak domains, none of them significant on its own. As a rule:
#
# - If the E-values of the sequence and of its best domain are both significant, the sequence is probably homologous to
#   the query.
# - If only that of the sequence is, it may be a distant homolog with several domains. But it can also be
#   a repetitive sequence, where all the repeats have a weak match by chance.
#
# ## The table of domains
#
# The second part of the report has a table of the domains of each hit, in the order of the sequence. They
# are the elements of `hit.domains`, each one a [`HMMER.Domain`](@ref):

domain = only(result).domains[2]
(; domain.score, domain.bias, domain.c_evalue, domain.i_evalue, domain.included)

# The mark `!` means that the domain is `included`, that is, that it satisfies the inclusion thresholds,
# and `?` that it doesn't.
#
# There are two E-values for each domain:
#
# - The **independent E-value** (`i-Evalue`, `i_evalue`) is that of the sequence if this were its only domain. If it is significant,
#   this domain is enough to say that the sequence is homologous.
# - The **conditional E-value** (`c-Evalue`, `c_evalue`) assumes that we already know that the reported sequences are homologous, and
#   asks how many more domains with this score would be found in them by chance. It is useful, with some
#   caution, to judge the weak domains of a sequence that also has strong ones.
#
# They are the same above because there is only one sequence. The option `Z` sets
# the number of sequences for the E-values. With 570,000, about the size of
# Swiss-Prot, the independent E-values are 570,000 times larger:

result = HMMER.search(fn3, sevenless; Z = 570_000)
for domain in only(result).domains
    println(domain, "  c-Evalue ", round(domain.c_evalue; sigdigits = 2), "  i-Evalue ", round(domain.i_evalue; sigdigits = 2))
end

# In a real search of Swiss-Prot, the conditional E-values would also be larger, in
# proportion to the number of reported sequences. The option `domZ` sets that number.
#
# ### Coordinates
#
# There are three pairs of coordinates. All start at 1 and include both ends:
#
# - `hmmfrom` and `hmm to`: the positions of the model in the alignment
# - `alifrom` and `ali to`: the residues of the sequence in the alignment
# - `envfrom` and `env to`: the **envelope**, the region of the sequence that
#   contains the domain with most of the probability, even if the details of its ends are not clear
#
# The symbols after each pair tell if the alignment reaches the ends: `[` and `]` mean that it reaches the
# first and the last position, and `.` that it stops before.

alignment = domain.alignment
(; alignment.hmm_from, alignment.hmm_to, alignment.seq_from, alignment.seq_to, domain.env_from, domain.env_to)

# Use the envelope to annotate where the domains of a sequence are. The envelopes of weak domains that are close to each
# other can overlap, because it is uncertain where one ends and the next one begins.
#
# `acc` (`domain.accuracy`) is the average probability that each aligned residue is in the right place.
#
# ## Alignments
#
# The report then has the alignment of each domain, which is its field `alignment`:

domain.alignment

# From top to bottom, the lines are:
#
# - Annotation of the alignment that the profile comes from, if it has any: secondary structure
#   (`CS`) and reference columns (`RF`).
# - The consensus of the profile. Residues with a probability of at least 50% (90% for DNA) are in upper
#   case. A `.` is an insertion in the sequence.
# - The matches: a letter if the residue is that of the consensus, and `+` if its score is positive.
# - The sequence. A `-` is a deletion.
# - The confidence in each aligned residue (`PP`): `0` is a probability below 5%, `1` is from 5 to 15%, and so on up to
#   `9`, from 85 to 95%, and `*`, above 95%. It usually gets worse near insertions, deletions and ends.
#
# These lines are fields of the [`HMMER.Alignment`](@ref):

alignment.sequence

# ## Thresholds
#
# There are two kinds of thresholds. Those for **reporting** decide what is in the results, and those for
# **inclusion** decide what is considered a true match: what is marked as `included`, and goes into
# the alignment of all hits. Both exist for sequences and for domains, and can be E-values or scores in bits:
#
# |           | Sequence: E-value  | Sequence: score | Domain: E-value       | Domain: score |
# |:----------|:-------------------|:----------------|:----------------------|:--------------|
# | Reporting | `E` (10)           | `T`             | `domE` (10)           | `domT`        |
# | Inclusion | `incE` (0.01)      | `incT`          | `incdomE` (0.01)      | `incdomT`     |
#
# The defaults are in parentheses. Thresholds for domains apply to conditional E-values. The profiles of Pfam and
# other databases have their own thresholds, chosen for each family. `cut_ga=true` uses the gathering thresholds,
# those that decide what belongs to the family; `cut_nc` and `cut_tc` are less and more strict:

result = HMMER.search(fn3, sevenless; cut_ga = true)
fn3.ga, length(only(result).domains), count(domain -> domain.included, only(result).domains)

# ## Alignment of all hits
#
# `HMMER.MSA` aligns all the domains that satisfy the inclusion thresholds to the profile. This is the
# file `A` that `hmmsearch` returns:

HMMER.write_msa(stdout, HMMER.MSA(result), "afa")

# ## Statistics
#
# The report ends with how many sequences passed each stage of the search, which are in
# `result.counts`. The first stages are fast filters that discard most sequences; here all pass, because
# all are globins:

result = HMMER.search(globins, tutorial_file("globins45.fa"))
result.counts

# [The search pipeline](@ref) explains these stages, and the options to control them.
