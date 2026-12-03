using Test
root=normpath(joinpath(@__DIR__,".."))
project=@__DIR__
runfile(path)=success(pipeline(`$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$project $(joinpath(root,path))`;stdout=stdout,stderr=stderr))
@testset "SAIGA generic local validation" begin
    for profile in ("halo-stencil","adapter-independence","region-program","cartesian-profile")
        @test runfile("conformance/cases/$profile/runtests.jl")
    end
    @test runfile("examples/opaque-module/test/runtests.jl")
    @test runfile("implementations/julia-complex-blas/test/runtests.jl")
end
if "--mpi" in ARGS
    withenv("SAIGA_TEST_PROJECT"=>project) do
        @testset "SAIGA generic MPI validation" begin
            @test runfile("examples/distributed-primitives-enzyme/test/runtests.jl")
            @test runfile("examples/opaque-multistage-mpi/test/runtests.jl")
            @test runfile("examples/derived-field-enzyme-mpi/test/runtests.jl")
        end
    end
end
