using MPI
using Test

# Set this only when validating with an explicitly prepared alternative environment.
project = get(ENV, "SAIGA_TEST_PROJECT", normpath(joinpath(@__DIR__, "..")))
@testset "application independence" begin
    application_case = joinpath(@__DIR__, "application_only.jl")
    @test success(`$(Base.julia_cmd()) --startup-file=no --project=@stdlib $application_case`)
end
launcher = MPI.mpiexec()
cases = (
    "plain array" => joinpath(@__DIR__, "mpi_case.jl"),
    "user-defined field adapter" => joinpath(@__DIR__, "custom_type_mpi_case.jl"),
    "halo mutation and resources" =>
        joinpath(@__DIR__, "transfer_semantics_mpi_case.jl"),
    "callable activity and direct Enzyme" => joinpath(@__DIR__, "callable_mpi_case.jl"),
    "Cartesian 2D field" => joinpath(@__DIR__, "cartesian_2d_mpi_case.jl"),
    "matrix component contracts" => joinpath(@__DIR__, "matrix_components_mpi_case.jl"),
    "mixed field and fixed metadata" => joinpath(@__DIR__, "mixed_field_mpi_case.jl"),
    "runtime activity safety" => joinpath(@__DIR__, "runtime_activity_mpi_case.jl"),
)

@testset "distributed primitive Enzyme real-MPI launcher" begin
    for (case_name, case_file) in cases
        @testset "$case_name" begin
            for nranks in (1, 2, 4)
                command = `$(launcher) -n $nranks $(Base.julia_cmd()) --startup-file=no --project=$project $case_file`
                @test success(pipeline(command; stdout=stdout, stderr=stderr))
            end
        end
    end
end
