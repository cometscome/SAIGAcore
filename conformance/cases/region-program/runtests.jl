using Test

include(joinpath(
    @__DIR__, "..", "..", "..", "implementations", "julia", "src", "SAIGA.jl",
))
using .SAIGA

@testset "SAIGA region-program core" begin
    square = LocalRegion(
        :square,
        [:x],
        [:y],
        context -> begin
            set_primal!(context, :y, primal(context, :x) .^ 2)
            nothing
        end,
        (context, _tape) -> begin
            x = primal(context, :x)
            dy = cotangent(context, :y)
            set_cotangent!(context, :x, 2 .* x .* dy)
            nothing
        end;
        effect=:initialize_all_owned,
        ad_policy=:custom,
        reverse_state=:recompute,
    )
    total = ReductionNode(
        :sum,
        [:y],
        [:J],
        context -> begin
            set_primal!(context, :J, sum(primal(context, :y)))
            nothing
        end,
        (context, _tape) -> begin
            y = primal(context, :y)
            set_cotangent!(context, :y, fill(cotangent(context, :J), length(y)))
            nothing
        end;
        reduction_kind=:sum,
        effect=:initialize_all_owned,
        ad_policy=:custom,
        reverse_state=:none,
    )
    program = RegionProgram([:x], [square, total], :J, [:x])
    context = RegionContext(Dict{Symbol,Any}(:x => [1.0, -2.0, 3.0]))
    value, gradients, trace = run_program!(program, context)

    @test value == 14.0
    @test gradients[:x] == [2.0, -4.0, 6.0]
    @test trace.forward_order == [:square, :sum]
    @test trace.reverse_order == [:sum, :square]
    @test trace.node_kinds == [:local, :reduction]

    description = describe_program(program)
    @test description.objective == :J
    @test description.nodes[1].reads == [:x]
    @test description.nodes[2].kind == :reduction

    doubled_request = DerivativeRequest(
        program;
        wrt=[:x],
        seeds=Dict{Symbol,Any}(:J => 2.0),
    )
    doubled_context = RegionContext(Dict{Symbol,Any}(:x => [1.0, -2.0, 3.0]))
    doubled_value, doubled_gradients, _ =
        run_program!(program, doubled_context, doubled_request)
    @test doubled_value == 14.0
    @test doubled_gradients[:x] == [4.0, -8.0, 12.0]

    constant_request = DerivativeRequest(
        program;
        wrt=Symbol[],
        seeds=Dict{Symbol,Any}(),
    )
    constant_context = RegionContext(Dict{Symbol,Any}(:x => [1.0, -2.0, 3.0]))
    constant_value, constant_gradients, constant_trace =
        run_program!(program, constant_context, constant_request)
    @test constant_value == 14.0
    @test isempty(constant_gradients)
    @test isempty(constant_trace.reverse_order)

    @test_throws ArgumentError DerivativeRequest(program; wrt=[:missing])
    @test_throws ArgumentError DerivativeRequest(
        program; wrt=[:x], seeds=Dict{Symbol,Any}(),
    )

    noop_forward = context -> nothing
    noop_reverse = (context, tape) -> nothing
    @test_throws ArgumentError LocalRegion(
        :bad_effect, [:x], [:y], noop_forward, noop_reverse; effect=:unknown,
    )
    unavailable = LocalRegion(
        :unavailable, [:missing], [:y], noop_forward, noop_reverse;
        ad_policy=:none, reverse_state=:none,
    )
    @test_throws ArgumentError RegionProgram([:x], [unavailable], :y, [:x])
    overwrite = LocalRegion(
        :overwrite, [:x], [:x], noop_forward, noop_reverse;
        effect=:overwrite, ad_policy=:none, reverse_state=:none,
    )
    @test_throws ArgumentError RegionProgram([:x], [overwrite], :x, [:x])
end
