using Test

include(joinpath(@__DIR__, "..", "..", "..", "implementations", "julia", "src", "SAIGA.jl"))
using .SAIGA

include(joinpath(@__DIR__, "..", "..", "..", "adapters", "reference-layouts", "julia", "ReferenceLayouts.jl"))
using .ReferenceLayouts

include(joinpath(@__DIR__, "..", "..", "..", "kernel-kit", "halo-stencil", "julia", "saiga_rule.jl"))
using .SAIGAHaloStencilRule

include(joinpath(@__DIR__, "..", "..", "..", "kernel-kit", "halo-stencil", "julia", "reference.jl"))
using .SAIGAHaloReference

function run_saiga(x, nranks, adapter, constructor)
    state = constructor(x, nranks)
    plan = SAIGA.saiga_plan(
        PeriodicLaplacianObjective(),
        SAIGA.Active(state);
        adapter,
        communication=SAIGA.PeriodicHaloExchange(),
    )
    return SAIGA.value_and_gradient!(plan)
end

@testset "SAIGA state-adapter independence" begin
    samples = (
        collect(1.0:8.0),
        [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2],
    )
    layouts = (
        (ChunkedAdapter(), chunked_state),
        (PaddedMatrixAdapter(), padded_matrix_state),
    )

    for x in samples, nranks in (1, 2, 4)
        expected_value, expected_gradient, expected_trace =
            SAIGAHaloReference.value_and_gradient(x, nranks)

        for (adapter, constructor) in layouts
            value, gradient, trace = run_saiga(x, nranks, adapter, constructor)
            @test value == expected_value
            @test gradient == expected_gradient
            @test trace.primal_halos.left == expected_trace.left_halo
            @test trace.primal_halos.right == expected_trace.right_halo
            @test trace.halo_cotangents_before_reverse.left ==
                  expected_trace.left_halo_cotangent_before_fold
            @test trace.halo_cotangents_before_reverse.right ==
                  expected_trace.right_halo_cotangent_before_fold
            @test iszero(trace.halo_cotangents_after_reverse.left)
            @test iszero(trace.halo_cotangents_after_reverse.right)
        end
    end
end
