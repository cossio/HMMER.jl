# # Getting started
#
# This page builds a profile from an alignment and searches sequences with it, first with Julia
# objects and then with files. The next ones explain the results and the other kinds of searches.
#
# ## Files of the tutorials
#
# The tutorials use files from the tutorial of HMMER, which are included in the package:
#
# - `globins4.sto`: an alignment of four globins, in Stockholm format
# - `globins45.fa`: 45 globins that are not aligned, in FASTA format
# - `HBB_HUMAN`: the sequence of human beta hemoglobin
# - `fn3.sto`: the seed alignment of fibronectin type III domains, from Pfam
# - `Pkinase.sto`: the seed alignment of protein kinase domains, from Pfam
# - `7LESS_DROME`: the sequence of the Sevenless protein of *Drosophila*, a receptor tyrosine kinase
#   with several fibronectin type III domains outside the cell and a kinase domain inside
# - `MADE1.sto`: an alignment of copies of the MADE1 transposable element, from Dfam
# - `dna_target.fa`: a piece of human chromosome 1, of 330,000 bases, that has copies of MADE1

using HMMER: HMMER

tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name)

# ## With Julia objects
#
# [`HMMER.read_msa`](@ref) reads an alignment, and [`HMMER.build`](@ref) makes a profile from it.
# This alignment has no name, so the profile needs one:

msa = HMMER.read_msa(tutorial_file("globins4.sto"))
globins = HMMER.build(msa; name = "globins4")

# [`HMMER.search`](@ref) compares the profile to each sequence of a file, or of a vector of
# [`HMMER.Sequence`](@ref)s. The result is a vector of hits, the most significant first:

result = HMMER.search(globins, tutorial_file("globins45.fa"))
length(result)

#-

first(result, 5)

# Each hit has one or more domains, which are the regions of the sequence that match the profile. Each
# domain has an alignment:

only(result[1].domains).alignment

# The fields of hits and domains are ordinary numbers and strings, to use in any computation:

[(; hit.name, hit.score, hit.evalue) for hit in result if hit.score > 205]

# [`HMMER.align`](@ref) makes a multiple alignment of any number of sequences to the profile:

aligned = HMMER.align(globins, tutorial_file("globins45.fa"))

# To save profiles and alignments, use [`HMMER.write_hmm`](@ref) and [`HMMER.write_msa`](@ref):

directory = mktempdir()
HMMER.write_hmm(joinpath(directory, "globins4.hmm"), globins)
HMMER.write_msa(joinpath(directory, "globins45.sto"), aligned, "stockholm")

# ## With files, like the original programs
#
# There is also a function for each program of HMMER, such as [`HMMER.hmmbuild`](@ref) and
# [`HMMER.hmmsearch`](@ref). They read files, and write the same files as the programs.
# Keyword arguments have the names of the options of the programs. The name of the profile
# is that of the file here, as with the program `hmmbuild`:

model = HMMER.hmmbuild(tutorial_file("globins4.sto"))
keys(model)

# The result has the paths of the files that were written: here, `hmmout` is that of the
# profile, and `o` is that of what the program prints.

hits = HMMER.hmmsearch(model.hmmout, tutorial_file("globins45.fa"); E = 1.0e-50)
keys(hits)

# `o` is the main report, and `tblout` is a table with one line for each hit, described in [Output tables](@ref):

foreach(println, first(eachline(hits.tblout), 8))

# These are temporary files, which are deleted when Julia exits. To keep one, copy it:

cp(hits.tblout, joinpath(directory, "globins.tbl"))
nothing #hide

# [From the command line to Julia](@ref) lists all the programs, with the functions that do the same with
# Julia objects.
#
# ## Where to go next
#
# - [Searching with a profile](@ref) explains what the scores, E-values and coordinates of the results mean.
# - [Searching with a sequence](@ref) is about `phmmer` and `jackhmmer`, which need no alignment.
# - [Annotating the domains of a sequence](@ref) searches a database of profiles, such as Pfam.
# - [Aligning sequences to a profile](@ref) explains the alignments that `hmmalign` makes.
# - [Searching DNA](@ref) finds matches in sequences as long as chromosomes.
# - [Working with profiles](@ref) shows how to summarize, draw, sample, mask and convert them.
#
# Profiles of known families are in [Pfam](https://www.ebi.ac.uk/interpro/entry/pfam/) for proteins, and in
# [Dfam](https://dfam.org) for transposable elements. Databases of protein sequences are in
# [UniProt](https://www.uniprot.org/downloads).
