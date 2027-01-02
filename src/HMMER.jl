"""
A Julia port of [HMMER](http://hmmer.org), software for the analysis of biological sequences
with profile hidden Markov models.
"""
module HMMER

# programs
public hmmbuild, hmmsearch, hmmpress, hmmscan, phmmer, jackhmmer, hmmfetch, hmmalign, hmmemit
public hmmconvert, hmmstat, hmmlogo, hmmsim, alimask, esl_reformat
public nhmmer, nhmmscan
# profile HMMs
public ProfileHMM, build, BuildResult, read_hmm, read_hmms, fetch_hmm, fetch_hmms, index_hmms, write_hmm, HMMReader
public emit, emit_alignment, consensus, model_statistics, logo
public simulate_scores, SimulatedScores, fit_scores, read_score_matrix
# searches
public search, search_iteratively, SearchRound, scan, SearchResult, Hit, Domain, Alignment
public press, PressedDatabase
public write_results, write_target_table, write_domain_table, write_pfam_table
public search_dna, scan_dna, DNASearchResult, write_dfam_table, write_alignment_scores, alignment_scores
# sequences and alignments
public align, Sequence, MSA, Alphabet, AMINO, DNA, RNA, HMMERError
public read_sequences, write_fasta, SequenceReader, read_msa, read_msas, write_msa, MSAReader
public mask, match_columns, unaligned_sequences

import Dates
import Mmap
import Printf
import Random
using Base.Cartesian: @nexprs
using Dates: DateTime, dayabbr, day, monthabbr, now, year
using CodecZlib: GzipDecompressor
using PrecompileTools: @compile_workload, @setup_workload
using Printf: @printf, @sprintf
using SIMD: Vec, shufflevector, vifelse, vload, vstore

include("utils.jl")

include("easel/alphabet.jl")
include("easel/random.jl")
include("easel/types.jl")
include("easel/files.jl")
include("easel/ssi.jl")
include("easel/msafile.jl")
include("easel/seqfile.jl")
include("easel/reformat.jl")

include("core/numerics.jl")
include("core/hmm.jl")
include("core/hmmfile.jl")
include("core/hmmer2.jl")
include("core/binaryhmm.jl")
include("core/prior.jl")
include("core/background.jl")
include("core/trace.jl")
include("core/cluster.jl")
include("core/weights.jl")
include("core/scorematrix.jl")
include("core/build.jl")
include("core/mask.jl")
include("core/tracealign.jl")

include("engine/parallel.jl")
include("engine/profile.jl")
include("engine/filters.jl")
include("engine/fwdback.jl")
include("engine/domains.jl")
include("engine/pipeline.jl")
include("engine/longtarget.jl")
include("engine/generic.jl")
include("engine/align.jl")
include("engine/search.jl")
include("engine/dnaoptions.jl")
include("engine/dnasearch.jl")
include("engine/pressed.jl")
include("engine/scan.jl")
include("engine/dnascan.jl")
include("engine/report.jl")
include("engine/iterate.jl")
include("engine/dnareport.jl")
include("core/calibrate.jl")
include("core/emit.jl")
include("core/stats.jl")
include("engine/simulate.jl")

include("programs.jl")
include("sequence_programs.jl")
include("dnaprograms.jl")
include("precompile.jl")

end
