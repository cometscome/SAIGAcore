using MPI
using Test

include(joinpath(@__DIR__, "design_diagnostics.jl"))

project = get(ENV, "SAIGA_TEST_PROJECT", normpath(joinpath(@__DIR__, "..")))
case_file = joinpath(@__DIR__, "mpi_case.jl")
launcher = MPI.mpiexec()

@testset "opaque multistage real-MPI launcher" begin
    for nranks in (1, 2, 4)
        command = `$(launcher) -n $nranks $(Base.julia_cmd()) --startup-file=no --project=$project $case_file`
        @test success(pipeline(command; stdout=stdout, stderr=stderr))
    end
end
