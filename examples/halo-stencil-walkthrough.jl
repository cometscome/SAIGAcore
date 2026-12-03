include(joinpath(
    @__DIR__,
    "..", "kernel-kit", "halo-stencil", "julia", "reference.jl",
))
using .SAIGAHaloReference

x = collect(1.0:8.0)
nranks = 2

field = partition_field(x, nranks)
set_halo!(field)
y = stencil(field)
value, gradient, trace = value_and_gradient(x, nranks)

println("SAIGA halo-stencil-v0 walkthrough")
println("global active state x = ", x)
println()

println("Forward halo exchange")
for rank in 1:nranks
    println(
        "  rank ", rank,
        ": [", field.left_halo[rank], "] ",
        field.owned[rank],
        " [", field.right_halo[rank], "]",
    )
end
println()

println("Local stencil outputs")
for rank in 1:nranks
    println("  rank ", rank, ": y = ", y[rank])
end
println("global objective J = 1/2 sum(abs2, y) = ", value)
println()

println("Reverse boundary before halo folding")
println("  d(left halo)  = ", trace.left_halo_cotangent_before_fold)
println("  d(right halo) = ", trace.right_halo_cotangent_before_fold)
println()

println("Reverse halo exchange adds ghost cotangents to their owners")
println("  dJ/dx = ", gradient)
println("  consumed left halo shadows  = ", trace.left_halo_cotangent_after_fold)
println("  consumed right halo shadows = ", trace.right_halo_cotangent_after_fold)
