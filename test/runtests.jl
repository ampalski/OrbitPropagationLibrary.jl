using OrbitPropagationLibrary
using OrbitPropagationLibrarySOFA
using Aqua
using Test
using BenchmarkTools

const tests = ["Utils", "Propagations/Numerical", "Propagations/STM", "Extras/aqua"]
@testset "OrbitPropagationLibrary.jl" begin
    @testset "Test $t" for t in tests
        include("$t.jl")
    end
end
