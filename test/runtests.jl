using Test: @testset

include("fixtures.jl")

module aqua_tests
    include("aqua.jl")
end
module compat_hygiene_tests
    include("compat_hygiene.jl")
end
module explicit_imports_tests
    include("explicit_imports.jl")
end
module format_tests
    include("formats.jl")
end
module hmmer_tests
    include("hmmer_programs.jl")
end
module easel_tests
    include("easel_miniapps.jl")
end
module native_tests
    include("native.jl")
end
module layers_tests
    include("layers.jl")
end

# HMMER's own test suite, ported; each in a single test set, to see all the failures
include("sampling.jl")
module testsuite_programs
    using Test: @testset
    @testset verbose = true "HMMER test suite: programs" begin
        include("testsuite_programs.jl")
    end
end
module testsuite_dna
    using Test: @testset
    @testset verbose = true "HMMER test suite: DNA searches" begin
        include("testsuite_dna.jl")
    end
end
module testsuite_units
    using Test: @testset
    @testset verbose = true "HMMER test suite: units" begin
        include("testsuite_units.jl")
    end
end
module testsuite_formats
    using Test: @testset
    @testset "HMMER test suite: file formats" begin
        include("testsuite_formats.jl")
    end
end

# also in a single test set
module parity_tests
    using Test: @testset
    @testset "parity" begin
        include("parity.jl")
    end
end
