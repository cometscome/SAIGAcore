using Test

include(joinpath(
    @__DIR__,
    "..", "..", "..",
    "kernel-kit", "halo-stencil", "julia", "reference.jl",
))
using .SAIGAHaloReference

function finite_difference_gradient(x, nranks; step=1.0e-6)
    gradient = similar(x, Float64)
    for index in eachindex(x)
        direction = zeros(Float64, length(x))
        direction[index] = step
        value_plus, _, _ = value_and_gradient(x + direction, nranks)
        value_minus, _, _ = value_and_gradient(x - direction, nranks)
        gradient[index] = (value_plus - value_minus) / (2 * step)
    end
    return gradient
end

@testset "SAIGA halo-stencil-v0" begin
    x = collect(1.0:8.0)

    @testset "explicit two-rank communication trace" begin
        value, gradient, trace = value_and_gradient(x, 2)

        @test trace.left_halo == [8.0, 4.0]
        @test trace.right_halo == [5.0, 1.0]
        @test value == 64.0
        @test gradient == [-24.0, 8.0, 0.0, 0.0, 0.0, 0.0, -8.0, 24.0]

        @test trace.left_halo_cotangent_before_fold == [8.0, 0.0]
        @test trace.right_halo_cotangent_before_fold == [0.0, -8.0]
        @test iszero(trace.left_halo_cotangent_after_fold)
        @test iszero(trace.right_halo_cotangent_after_fold)
    end

    @testset "decomposition-independent result" begin
        reference_value, reference_gradient, _ = value_and_gradient(x, 1)
        for nranks in (2, 4)
            value, gradient, _ = value_and_gradient(x, nranks)
            @test value == reference_value
            @test gradient == reference_gradient
        end
    end

    @testset "finite-difference gradient" begin
        sample = [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2]
        for nranks in (1, 2, 4)
            _, gradient, _ = value_and_gradient(sample, nranks)
            finite_difference = finite_difference_gradient(sample, nranks)
            @test gradient ≈ finite_difference rtol=1.0e-8 atol=1.0e-8
        end
    end

    @testset "invalid decomposition is explicit" begin
        @test_throws ArgumentError partition_field(x, 0)
        @test_throws ArgumentError partition_field(x, 3)
    end
end
