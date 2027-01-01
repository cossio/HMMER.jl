import ExplicitImports
import HMMER
using Test: @testset

@testset "ExplicitImports" begin
    # The documentation of `Base.IteratorSize` tells to return `Base.SizeUnknown()`, but Base doesn't declare it public.
    ExplicitImports.test_explicit_imports(HMMER; all_qualified_accesses_are_public = (; ignore = (:SizeUnknown,)))
end
