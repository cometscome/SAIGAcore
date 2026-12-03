include(joinpath(@__DIR__, "..", "implementations", "julia", "src", "SAIGA.jl"))
using .SAIGA

include(joinpath(@__DIR__, "..", "adapters", "reference-layouts", "julia", "ReferenceLayouts.jl"))
using .ReferenceLayouts

include(joinpath(@__DIR__, "..", "kernel-kit", "halo-stencil", "julia", "saiga_rule.jl"))
using .SAIGAHaloStencilRule

function execute(label, state, adapter)
    plan = SAIGA.saiga_plan(
        PeriodicLaplacianObjective(),
        SAIGA.Active(state);
        adapter,
        communication=SAIGA.PeriodicHaloExchange(),
    )
    value, gradient, trace = SAIGA.value_and_gradient!(plan)

    println(label)
    println("  primal halos = ", trace.primal_halos)
    println("  halo cotangents before reverse = ",
            trace.halo_cotangents_before_reverse)
    println("  value = ", value)
    println("  gradient on owned values = ", gradient)
    println()
end

x = collect(1.0:8.0)
nranks = 2

println("One SAIGA plan, two unrelated storage layouts")
println()
execute("ChunkedState: separate owned and halo vectors",
        chunked_state(x, nranks), ChunkedAdapter())
execute("PaddedMatrixState: halos are edge columns of one matrix",
        padded_matrix_state(x, nranks), PaddedMatrixAdapter())
