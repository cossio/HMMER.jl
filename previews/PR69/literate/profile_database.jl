# # Annotating the domains of a sequence
#
# Instead of searching many sequences with one profile, we may want to know which known domains a
# sequence has. For this, we search a database of profiles, such as Pfam, with the sequence.

using HMMER: HMMER
tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name);

# ## Make a database of profiles
#
# A database is just a file with many profiles, one after another. We make a tiny one with three families, in a
# temporary directory:

names = ["globins4", "fn3", "Pkinase"]
profiles = map(names) do name
    HMMER.build(HMMER.read_msa(tutorial_file("$name.sto")); name)
end
minifam = joinpath(mktempdir(), "minifam")
HMMER.write_hmm(minifam, profiles)

# A file with many alignments, such as `Pfam-A.seed`, becomes a database with a single call to
# [`HMMER.hmmbuild`](@ref). Its alignments must have names, in lines `#=GF ID`. Pfam also distributes its profiles,
# as the file `Pfam-A.hmm`.
#
# ## Prepare it: `hmmpress`
#
# [`HMMER.hmmpress`](@ref) makes four binary files next to the database, so that its profiles are read quickly. This is needed once, before
# using [`HMMER.hmmscan`](@ref):

pressed = HMMER.hmmpress(minifam)
basename.([pressed.h3m, pressed.h3i, pressed.h3f, pressed.h3p])

# They can be used by the original programs, and the other way around. If you change the database, run
# `hmmpress` again with `f=true`, to replace the files.
#
# ## Search it: `hmmscan`
#
# [`HMMER.scan`](@ref) searches the database with a sequence. The hits are now profiles:

sevenless = only(HMMER.read_sequences(tutorial_file("7LESS_DROME")))
result = HMMER.scan(sevenless, minifam)

# The Sevenless protein has fibronectin type III domains and a kinase domain, and is not a globin. This makes a table of its
# domains, leaving out those that are not significant:

domains = [
    (; hit.name, domain.env_from, domain.env_to, domain.score, domain.i_evalue)
        for hit in result for domain in hit.domains if domain.included
]
sort(domains; by = domain -> domain.env_from)

# `HMMER.scan` also takes the path of a file of sequences, and returns a result for each one. And it can search a vector of
# profiles, without files:

HMMER.scan(sevenless, profiles[1:2])

# With [`HMMER.hmmscan`](@ref), the same information is in the file `domtblout`:

files = HMMER.hmmscan(minifam, tutorial_file("7LESS_DROME"))
foreach(println, first(eachline(files.domtblout), 6))

# ## `hmmscan` or `hmmsearch`?
#
# Both can compare a set of profiles to a set of sequences, and the scores are the same. The differences are:
#
# - **E-values**: the size of the search is the number of targets, which are profiles for `hmmscan` and sequences for
#   `hmmsearch`. So the E-values of the same comparison are different.
# - **Speed**: `hmmsearch` is usually faster, unless there are many more profiles than sequences. To annotate a whole
#   proteome with Pfam, use `hmmsearch`; for a few sequences, `hmmscan`.
# - **Order**: `hmmscan` gives the results by sequence, and `hmmsearch` by profile.
#
# To annotate with Pfam, use the thresholds of each family, with the option `cut_ga=true`.
#
# ## Look inside a database
#
# [`HMMER.hmmstat`](@ref) summarizes each profile:

foreach(println, Iterators.filter(!startswith("# "), eachline(HMMER.hmmstat(minifam).o)))

# The columns are the number, name and accession of the profile, the number of sequences and the effective number of them it was
# built from, its length, and four statistics that [Working with profiles](@ref) explains.
#
# [`HMMER.fetch_hmm`](@ref) gets a profile by its name or accession. `hmmpress` makes an index, so that this is fast even in a large
# file. [`HMMER.hmmfetch`](@ref) with `index=true` makes one without the other files.

HMMER.fetch_hmm(minifam, "Pkinase")

# [`HMMER.HMMReader`](@ref) goes through the profiles one at a time, without having them all in memory:

[(; hmm.name, positions = length(hmm)) for hmm in HMMER.HMMReader(minifam)]
