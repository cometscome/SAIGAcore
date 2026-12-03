using Test

include(joinpath(
    @__DIR__, "..", "..", "..", "profiles", "cartesian", "julia", "CartesianProfile.jl",
))
using .SAIGACartesian

@testset "SAIGA D-dimensional Cartesian contracts" begin
    @test CartesianDomain((16,)) isa CartesianDomain{1}
    @test CartesianDomain((8, 10), (true, false)) isa CartesianDomain{2}
    @test CartesianDomain((4, 6, 8); periodic=(true, true, false)) isa
          CartesianDomain{3}

    pointwise = CartesianFootprint((0, 0, 0))
    @test halo_widths(pointwise) == (lower=(0, 0, 0), upper=(0, 0, 0))

    asymmetric = CartesianFootprint(
        (0, 0, 0),
        (-2, 0, 0),
        (1, 0, 0),
        (0, -1, 0),
        (0, 0, 3),
    )
    @test halo_widths(asymmetric) == (lower=(2, 1, 0), upper=(1, 0, 3))

    @test_throws ArgumentError CartesianDomain((8, 0))
    @test_throws ArgumentError CartesianFootprint([(0, 0), (0, 0)])
end
