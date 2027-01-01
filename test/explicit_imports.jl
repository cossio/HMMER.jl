import ExplicitImports
import HMMER
using Test: @testset

# Names that Base and SIMD don't declare public, and that have no public equivalent.
# The README of SIMD documents the two it has here.
const NON_PUBLIC = (
    :Cartesian, :IOError, :SizeUnknown, :StringVector, # Base
    :add_saturate, :sub_saturate, # SIMD
)

@testset "ExplicitImports" begin
    ExplicitImports.test_explicit_imports(HMMER; all_qualified_accesses_are_public = (; ignore = NON_PUBLIC))
end
