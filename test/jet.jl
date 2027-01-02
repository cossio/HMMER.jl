# JET (https://aviatesk.github.io/JET.jl) analyses the code from the types that Julia infers, without
# running it. Only problems in the code of HMMER count (`target_modules`), not those that JET sees in
# Base when it is called from here.

import HMMER
using HMMER: Background, DPMatrix, GenericMatrix, Hit, LengthModel, LogOdds, LongTargetProfile, LongTargetState,
    Origin, ProfileHMM, SearchCounts, SearchOptions, SearchProfile, Segment, Sequence, SpecialScores, Trace, Window, Workspace
using JET: test_opt, test_package
using Test: @testset

const target_modules = (HMMER,)

# Calls without a matching method, undefined names and fields, and so on. To find out more about a
# report, use `JET.report_package` with the same arguments. Most are about values that can be `nothing`,
# and go away by assigning a field to a variable before checking it, or with a type assertion.
@testset "possible errors" begin
    test_package(HMMER; target_modules)
end

# Calls of methods that are only known when the program runs, and variables that closures make
# unstable. They are fine where little time is spent, so this only checks what runs for each sequence.
@testset "type stability" begin
    @testset "$f" for (f, types...) in (
            # filters
            (HMMER.msv_score, SearchProfile, LengthModel, Vector{UInt8}, Ptr{UInt8}, Int),
            (HMMER.viterbi_score, SearchProfile, LengthModel, Vector{Int16}, Ptr{UInt8}, Int),
            (HMMER.viterbi_score, SearchProfile, LengthModel, Vector{Int16}, Ptr{UInt8}, Int, Int, Vector{Window}),
            (HMMER.set_filter!, Background, Int, Vector{Float32}),
            # Forward, Backward and the alignment
            (HMMER.forward!, DPMatrix, SearchProfile, LengthModel, Ptr{UInt8}, Int, Val{false}),
            (HMMER.forward!, DPMatrix, SearchProfile, LengthModel, Ptr{UInt8}, Int, Val{true}),
            (HMMER.backward!, DPMatrix, DPMatrix, SearchProfile, LengthModel, Ptr{UInt8}, Int, Val{false}),
            (HMMER.backward!, DPMatrix, DPMatrix, SearchProfile, LengthModel, Ptr{UInt8}, Int, Val{true}),
            (HMMER.decode!, DPMatrix, DPMatrix, DPMatrix, LengthModel),
            (HMMER.optimal_accuracy!, DPMatrix, DPMatrix, SearchProfile, LengthModel),
            (HMMER.optimal_accuracy_trace!, Trace, DPMatrix, DPMatrix, SearchProfile, LengthModel),
            (HMMER.align_sequence, Workspace, SearchProfile, Vector{UInt8}),
            # domains
            (HMMER.align_domain!, Workspace, SearchProfile, LengthModel, Sequence, Int, Int, Bool),
            (HMMER.stochastic_trace!, Trace, HMMER.MersenneRNG, DPMatrix, SearchProfile, LengthModel),
            (HMMER.cluster_domains!, Workspace, SearchProfile, LengthModel, Sequence, Int, Int),
            (HMMER.find_domains!, Workspace, SearchProfile, LengthModel, Sequence),
            # everything for one sequence
            (HMMER.compare!, Workspace, SearchProfile, Background, Sequence, Int, SearchOptions, SearchCounts),
            # DNA
            (HMMER.ssv_windows!, Vector{Window}, LongTargetProfile, Background, Vector{UInt8}, Ptr{UInt8}, Int, Float64),
            (HMMER.ssv_windows!, Vector{Window}, HMMER.SSVModel, Background, Vector{UInt8}, Ptr{UInt8}, Int, Float64),
            (HMMER.search_windows!, Vector{Hit}, Workspace, LongTargetState, Vector{Window}, Vector{UInt8}, Origin, SearchOptions, SearchCounts),
            (HMMER.search_long_target!, Vector{Hit}, Workspace, LongTargetState, Vector{UInt8}, Origin, SearchOptions, SearchCounts),
            # without vectors, for simulations
            (HMMER.fill_matrix!, typeof(HMMER.fast_logsum), GenericMatrix, HMMER.NodeScores, Vector{UInt8}, SpecialScores),
            (HMMER.viterbi_path_length, GenericMatrix, LogOdds, Vector{UInt8}, SpecialScores),
            # models
            (HMMER.ScoreSystem, HMMER.Alphabet),
            (HMMER.effective_sequence_number, ProfileHMM, Background, HMMER.Prior, HMMER.BuildOptions),
        )
        test_opt(f, types; target_modules)
    end
end
