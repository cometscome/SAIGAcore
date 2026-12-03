using MPI
using Test

include(joinpath(
    @__DIR__, "..", "..", "..", "implementations", "julia", "src", "SAIGA.jl",
))
using .SAIGA

include(joinpath(
    @__DIR__, "..", "..", "..", "profiles", "cartesian", "julia", "CartesianProfile.jl",
))
using .SAIGACartesian

include(joinpath(
    @__DIR__, "..", "..", "..", "profiles", "cartesian", "julia", "CartesianMPI.jl",
))
using .SAIGACartesianMPI

include(joinpath(@__DIR__, "..", "src", "DerivedFieldApplication.jl"))
using .DerivedFieldApplication

include(joinpath(@__DIR__, "..", "src", "DerivedFieldMPIBridge.jl"))
using .DerivedFieldMPIBridge

function serial_value(values, parameters)
    q = zeros(eltype(values), length(values) + 2)
    make_q!(q, values, parameters)
    q[1] = q[end - 1]
    q[end] = q[2]
    v = similar(values)
    return stencil_objective!(v, q, parameters, one(eltype(values)))
end

function serial_finite_difference(values, parameters; step=1.0e-6)
    gradient = zeros(eltype(values), length(values))
    for index in eachindex(values)
        plus = copy(values)
        minus = copy(values)
        plus[index] += step
        minus[index] -= step
        gradient[index] =
            (serial_value(plus, parameters) - serial_value(minus, parameters)) /
            (2 * step)
    end
    return gradient
end

function serial_parameter_finite_difference(values, parameters; step=1.0e-6)
    producer_plus = DerivedParameters(
        parameters.producer_scale + step,
        parameters.stencil_scale,
    )
    producer_minus = DerivedParameters(
        parameters.producer_scale - step,
        parameters.stencil_scale,
    )
    stencil_plus = DerivedParameters(
        parameters.producer_scale,
        parameters.stencil_scale + step,
    )
    stencil_minus = DerivedParameters(
        parameters.producer_scale,
        parameters.stencil_scale - step,
    )
    return DerivedParameters(
        (serial_value(values, producer_plus) - serial_value(values, producer_minus)) /
        (2 * step),
        (serial_value(values, stencil_plus) - serial_value(values, stencil_minus)) /
        (2 * step),
    )
end

initialized_here = !MPI.Initialized()
initialized_here && MPI.Init()

comm = MPI.COMM_WORLD
rank = MPI.Comm_rank(comm)
nranks = MPI.Comm_size(comm)
root = 0
values = [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2, 0.35, 0.8, -0.55, 1.3]
length(values) % nranks == 0 || error("global length must divide the rank count")
local_size = length(values) ÷ nranks
first_global = rank * local_size + 1
local_values = values[first_global:first_global + local_size - 1]
parameters = DerivedParameters(0.2, -0.15)
plan = DerivedFieldPlan(comm; root)

value, local_gradient, trace = value_and_gradient(plan, local_values, parameters)
global_gradient = MPI.Gather(local_gradient, comm; root)
enzyme_local_gradient = zeros(eltype(local_values), length(local_values))
enzyme_value = enzyme_value_and_gradient!(
    enzyme_local_gradient,
    plan,
    local_values,
    parameters,
)
enzyme_global_gradient = MPI.Gather(enzyme_local_gradient, comm; root)

# Enzyme `Duplicated` shadows are accumulators.  Verify that SAIGA's custom
# reverse rule preserves an existing contribution instead of overwriting it.
initial_contribution = convert(eltype(local_values), 0.125)
accumulated_gradient = fill(initial_contribution, length(local_values))
accumulated_value = enzyme_value_and_gradient!(
    accumulated_gradient,
    plan,
    local_values,
    parameters,
)
accumulated_global_gradient = MPI.Gather(accumulated_gradient, comm; root)

parameter_value, parameter_gradient =
    enzyme_parameter_gradient(plan, local_values, parameters)

both_local_gradient = zeros(eltype(local_values), length(local_values))
both_value, both_parameter_gradient = enzyme_value_and_u_parameter_gradient!(
    both_local_gradient,
    plan,
    local_values,
    parameters,
)
both_global_gradient = MPI.Gather(both_local_gradient, comm; root)

constant_value = enzyme_constant_value(plan, local_values, parameters)
local_halos_cleared =
    iszero(trace.dq_ghost_after.left) && iszero(trace.dq_ghost_after.right)
all_halos_cleared = MPI.Allreduce(local_halos_cleared ? 1 : 0, MPI.MIN, comm)
local_had_ghost_cotangent =
    !iszero(trace.dq_ghost_before.left) || !iszero(trace.dq_ghost_before.right)
some_ghost_cotangent =
    MPI.Allreduce(local_had_ghost_cotangent ? 1 : 0, MPI.MAX, comm)

if rank == root
    expected_value = serial_value(values, parameters)
    finite_difference = serial_finite_difference(values, parameters)
    finite_parameter_difference =
        serial_parameter_finite_difference(values, parameters)
    @testset "whole-array Enzyme regions with derived-field MPI ($nranks ranks)" begin
        @test value ≈ expected_value atol=2.0e-13 rtol=2.0e-13
        @test global_gradient ≈ finite_difference atol=4.0e-8 rtol=4.0e-8
        @test all_halos_cleared == 1
        @test some_ghost_cotangent == 1
        @test length(trace.q) == local_size + 2
        @test length(trace.v) == local_size
        @test trace.program.forward_order ==
            [:produce_q, :halo_q, :stencil_objective, :global_sum]
        @test trace.program.reverse_order ==
            [:global_sum, :stencil_objective, :halo_q, :produce_q]
        @test trace.program.node_kinds == [:local, :transfer, :local, :reduction]
        @test enzyme_value ≈ value atol=2.0e-13 rtol=2.0e-13
        @test enzyme_global_gradient ≈ global_gradient atol=2.0e-13 rtol=2.0e-13
        @test accumulated_value ≈ value atol=2.0e-13 rtol=2.0e-13
        @test accumulated_global_gradient .- initial_contribution ≈ global_gradient atol=2.0e-13 rtol=2.0e-13
        @test parameter_value ≈ value atol=2.0e-13 rtol=2.0e-13
        @test parameter_gradient.producer_scale ≈
            finite_parameter_difference.producer_scale atol=4.0e-8 rtol=4.0e-8
        @test parameter_gradient.stencil_scale ≈
            finite_parameter_difference.stencil_scale atol=4.0e-8 rtol=4.0e-8
        @test both_value ≈ value atol=2.0e-13 rtol=2.0e-13
        @test both_global_gradient ≈ global_gradient atol=2.0e-13 rtol=2.0e-13
        @test both_parameter_gradient.producer_scale ≈
            finite_parameter_difference.producer_scale atol=4.0e-8 rtol=4.0e-8
        @test both_parameter_gradient.stencil_scale ≈
            finite_parameter_difference.stencil_scale atol=4.0e-8 rtol=4.0e-8
        @test constant_value ≈ value atol=2.0e-13 rtol=2.0e-13
    end
end

MPI.Barrier(comm)
initialized_here && MPI.Finalize()
