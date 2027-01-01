# # Aligning sequences to a profile
#
# A profile can align any number of sequences, even millions, because each one is aligned to the
# profile and not to the others. This is how the full alignments of Pfam are made from small
# seed alignments.

using HMMER: HMMER
tutorial_file(name) = joinpath(pkgdir(HMMER), "test", "data", name);

# [`HMMER.align`](@ref) returns an alignment, an [`HMMER.MSA`](@ref). [`HMMER.hmmalign`](@ref) does the same with files.

globins = HMMER.build(HMMER.read_msa(tutorial_file("globins4.sto")); name = "globins4")
sequences = HMMER.read_sequences(tutorial_file("globins45.fa"))
msa = HMMER.align(globins, sequences[1:4])
HMMER.write_msa(stdout, msa, "stockholm")

# ## Matches and insertions
#
# There are two kinds of columns:
#
# - **Match columns** are positions of the profile. Residues are in upper case, and a `-` is a deletion.
#   They have an `x` in the line `#=GC RF`, the field `rf` of the alignment.
# - **Insert columns** have residues between two positions of the profile. They are in lower case, and a `.` fills the
#   place of the sequences without an insertion.
#
# Residues in insert columns are **not aligned** to each other. If a sequence has 10 residues between two positions of the
# profile and another has 2, the columns where those 2 are have no meaning: half of an insertion is placed on the left, and the
# other half on the right. So insertions may look misaligned. Leave them out of any analysis that compares
# the residues of a column:

matches = findall(==(UInt8('x')), msa.rf)
only_matches = HMMER.MSA([String(row[matches]) for row in msa.rows], msa.names)
HMMER.write_msa(stdout, only_matches, "afa")

# Now every sequence has one symbol for each match column. Match columns where no sequence has a residue are left out of
# the alignment, so there can be fewer of them than positions in the profile.
#
# ## Confidence
#
# The lines `PP` give the probability that each residue is where it should be, with a symbol from `0` to `9`, or `*` for more than
# 95%. For an insertion, it is that of being inserted there, not of being in that column. `#=GC PP_cons` is the average of each column. This
# is useful, for example, to remove unreliable columns before making a phylogenetic tree:

confident = filter(column -> Char(msa.pp_cons[column]) in "89*", matches)
length(confident), length(matches)

# ## Ends of the sequences
#
# Alignments are local: if the ends of a sequence don't match the profile well, they are left as unaligned residues, even if
# the sequence and the profile are both complete. These residues are in lower case, in the first and last columns. With `trim=true`,
# they are left out.
#
# ## Add sequences to an alignment
#
# With `mapali`, the alignment that the profile was built from is included in the result, as it was, above the new
# sequences:

seed = HMMER.read_msa(tutorial_file("globins4.sto"))
extended = HMMER.align(globins, sequences; mapali = seed)

# ## Formats
#
# [`HMMER.write_msa`](@ref) writes other formats, such as `"afa"` (aligned FASTA), `"clustal"`, `"a2m"` or `"phylip"`. [`HMMER.esl_reformat`](@ref)
# converts files from one format to another. [File formats](@ref) describes them. Only Stockholm has the annotation.

HMMER.write_msa(stdout, msa, "clustal")
