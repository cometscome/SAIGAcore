using Test

include(joinpath(
    @__DIR__, "..", "..", "..", "implementations", "julia", "src", "SAIGA.jl",
))
using .SAIGA

include(joinpath(@__DIR__, "..", "src", "HiddenApplication.jl"))
using .HiddenApplication

include(joinpath(@__DIR__, "..", "src", "HiddenApplicationBridge.jl"))
using .HiddenApplicationBridge

function run_opaque(values, nranks, operator)
    state = make_field(values, nranks)
    adapter = HiddenFieldAdapter(state)
    rule = OpaqueEnzymeRule(operator)
    plan = SAIGA.saiga_plan(
        rule,
        SAIGA.Active(state);
        adapter,
        communication=SAIGA.PeriodicHaloExchange(),
    )
    return SAIGA.value_and_gradient!(plan)
end

function finite_difference_gradient(values, nranks, operator; step=1.0e-6)
    gradient = zeros(Float64, length(values))
    for index in eachindex(values)
        plus = copy(values)
        minus = copy(values)
        plus[index] += step
        minus[index] -= step
        value_plus, _, _ = run_opaque(plus, nranks, operator)
        value_minus, _, _ = run_opaque(minus, nranks, operator)
        gradient[index] = (value_plus - value_minus) / (2 * step)
    end
    return gradient
end

@testset "opaque application boundary" begin
    application_source = read(joinpath(
        @__DIR__, "..", "src", "HiddenApplication.jl",
    ), String)
    bridge_source = read(joinpath(
        @__DIR__, "..", "src", "HiddenApplicationBridge.jl",
    ), String)

    @test !occursin("using Enzyme", application_source)
    @test !occursin("using ..SAIGA", application_source)
    @test !occursin("._storage", bridge_source)
    @test !occursin("_hidden_local_formula", bridge_source)
    @test :_hidden_local_formula ∉ names(HiddenApplication)

    operator = SecretStencil(0.2, -0.15)
    @test footprint(operator_port(operator), operator) == (-1, 0, 1)
end

@testset "opaque nonlinear operator through Enzyme and halo reverse" begin
    values = [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2]
    operator = SecretStencil(0.2, -0.15)

    reference_value, reference_gradient, _ = run_opaque(values, 1, operator)
    for nranks in (1, 2, 4)
        value, gradient, trace = run_opaque(values, nranks, operator)
        finite_difference = finite_difference_gradient(values, nranks, operator)

        @test value ≈ reference_value atol=2.0e-14 rtol=2.0e-14
        @test gradient ≈ reference_gradient atol=2.0e-13 rtol=2.0e-13
        @test gradient ≈ finite_difference atol=2.0e-8 rtol=2.0e-8
        if nranks > 1
            @test any(x -> !iszero(x), trace.halo_cotangents_before_reverse.left) ||
                  any(x -> !iszero(x), trace.halo_cotangents_before_reverse.right)
        end
        @test iszero(trace.halo_cotangents_after_reverse.left)
        @test iszero(trace.halo_cotangents_after_reverse.right)
    end
end
