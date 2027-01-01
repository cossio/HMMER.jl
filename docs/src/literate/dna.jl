# # Searching DNA
#
# [`HMMER.hmmsearch`](@ref) asks if each sequence, as a whole, is homologous to the query. This makes little sense
# for a chromosome. [`HMMER.nhmmer`](@ref) and [`HMMER.nhmmscan`](@ref) look instead for regions of long
# DNA or RNA sequences that match, and each of them is a hit. They go along the sequence in windows, so that memory is not a problem.

using HMMER: HMMER
tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name);

# ## Build the profile
#
# Profiles of DNA are built in the same way as those of proteins. The type of sequence is detected. MADE1 is a
# transposable element, with many copies in the human genome:

made1 = HMMER.build(HMMER.read_msa(tutorial_file("MADE1.sto")))

# These profiles have another parameter, `max_length`, which is the column `W` in the output of `hmmbuild`. It is an upper bound on the length of
# a hit, which is exceeded with a probability of 1e-7. Searches use it as the size of their windows. The options `w_beta` and
# `w_length` change it.

length(made1), made1.max_length

# ## Search a long sequence
#
# [`HMMER.search_dna`](@ref) searches both strands of the sequences. This one is a piece of human chromosome 1, of 330,000 bases:

result = HMMER.search_dna(made1, tutorial_file("dna_target.fa"))

# Each hit has a single domain, with the alignment. Hits on the reverse strand have
# decreasing coordinates:

[(; alignment.seq_from, alignment.seq_to, hit.evalue, hit.included) for hit in result for alignment in (only(hit.domains).alignment,)]

# The first four hits come in pairs at the same places, one on each strand. This is because MADE1 is almost a palindrome. The two strands are
# searched independently, so elements with an orientation have a hit on only one of them. The options `watson` and `crick` search only
# the strand that is given, or only the reverse one.

only(result[1].domains).alignment

# The other fields mean the same as in [a search of proteins](@ref "Searching with a profile"). E-values take into account the length of the sequences, on both
# strands, instead of their number. To get the E-values of a search of, say, the whole human genome, set its size in
# megabases with `Z`, of one strand:

[hit.evalue for hit in HMMER.search_dna(made1, tutorial_file("dna_target.fa"); Z = 3100)]

# [`HMMER.write_results`](@ref) prints the report of `nhmmer`, and [`HMMER.write_target_table`](@ref) its table:

HMMER.write_target_table(stdout, result)

# ## Other queries
#
# The queries of [`HMMER.nhmmer`](@ref) can be in a file of profiles, of alignments or of sequences. It returns also the profiles that
# it makes, as `hmmout`:

files = HMMER.nhmmer(tutorial_file("MADE1.sto"), tutorial_file("dna_target.fa"))
HMMER.read_hmm(files.hmmout)

# With Julia objects, make the profile with [`HMMER.build`](@ref), also for a single sequence. It needs the alphabet then, and the
# gap probabilities that `nhmmer` uses:

element = HMMER.Sequence("element", String(HMMER.consensus(made1)))
single = HMMER.build(element; abc = HMMER.DNA, popen = 0.03125, pextend = 0.75)
HMMER.search_dna(single, tutorial_file("dna_target.fa"))

# ## Search a database of profiles
#
# [`HMMER.scan_dna`](@ref) and [`HMMER.nhmmscan`](@ref) find which profiles of a database, such as Dfam, match a sequence. They
# are like [`hmmscan` for proteins](@ref "Annotating the domains of a sequence"), and the file must be prepared with [`HMMER.hmmpress`](@ref):

chromosome = only(HMMER.read_sequences(tutorial_file("dna_target.fa")))
first(HMMER.scan_dna(chromosome, [made1]), 2)
