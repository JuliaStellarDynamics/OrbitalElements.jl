using OrbitalElements

using Test

# Shared utilities (checks, known issues, points, potentials). Test files using them
# include it themselves when run alone.
include("testutils.jl")

# A single top-level testset: every file runs even if a previous one has failures
@testset "OrbitalElements" begin
    include("test_potentials.jl")
    include("test_mappings.jl")
    include("test_allocs.jl")
end
