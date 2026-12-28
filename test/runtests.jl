using StacKK
using HDF5
using LinearAlgebra
using Scratch: with_scratch_directory
using Test

# All tests by default, or those given as arguments, e.g.
#   julia --project -e 'using Pkg; Pkg.test(test_args = ["orbits", "basis"])'
const TESTS = isempty(ARGS) ? ["models", "orbits", "basis", "response", "modes", "regression"] : ARGS

include("custom_models.jl")

@testset "StacKK" begin
    for name in TESTS
        @testset "$name" begin
            include("test_$name.jl")
        end
    end
end
