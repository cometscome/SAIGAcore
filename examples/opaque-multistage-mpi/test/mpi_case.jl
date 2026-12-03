using MPI
using Test

include(joinpath(@__DIR__, "..", "src", "HiddenMultistageApplication.jl"))
using .HiddenMultistageApplication

include(joinpath(@__DIR__, "..", "src", "MultistageMPIBridge.jl"))
using .MultistageMPIBridge

function serial_value(values, operator)
    port = operator_port(operator)
    stage1 = [evaluate_stage1(port, operator, value) for value in values]
    stage2 = similar(stage1)
    for index in eachindex(stage1)
        left = stage1[mod1(index - 1, length(stage1))]
        center = stage1[index]
        right = stage1[mod1(index + 1, length(stage1))]
        stage2[index] = evaluate_stage2(port, operator, left, center, right)
    end
    output = similar(stage2)
    for index in eachindex(stage2)
        left = stage2[mod1(index - 1, length(stage2))]
        center = stage2[index]
        right = stage2[mod1(index + 1, length(stage2))]
        output[index] = evaluate_stage3(port, operator, left, center, right)
    end
    return sum(abs2, output) / 2
end

function serial_finite_difference(values, operator; step=1.0e-6)
    gradient = zeros(Float64, length(values))
    for index in eachindex(values)
        plus = copy(values)
        minus = copy(values)
        plus[index] += step
        minus[index] -= step
        gradient[index] =
            (serial_value(plus, operator) - serial_value(minus, operator)) / (2 * step)
    end
    return gradient
end

initialized_here = !MPI.Initialized()
initialized_here && MPI.Init()

comm = MPI.COMM_WORLD
rank = MPI.Comm_rank(comm)
nranks = MPI.Comm_size(comm)
root = 0
values = [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2]
length(values) % nranks == 0 || error("global length must divide the rank count")
local_size = length(values) ÷ nranks
first_global = rank * local_size + 1
local_values = values[first_global:first_global + local_size - 1]
operator = SecretEvolution(0.2, 0.15, -0.1)
state = make_local_field(local_values)
plan = MultistagePlan(operator, state, comm; root)

value, local_gradient, trace, tape = value_and_gradient!(plan, state)
global_gradient = MPI.Gather(local_gradient, comm; root)
local_halos_cleared =
    iszero(trace.halo2_after.left) && iszero(trace.halo2_after.right) &&
    iszero(trace.halo1_after.left) && iszero(trace.halo1_after.right)
all_halos_cleared = MPI.Allreduce(local_halos_cleared ? 1 : 0, MPI.MIN, comm)
local_had_ghost_cotangent =
    !iszero(trace.halo2_before.left) || !iszero(trace.halo2_before.right) ||
    !iszero(trace.halo1_before.left) || !iszero(trace.halo1_before.right)
some_ghost_cotangent = MPI.Allreduce(local_had_ghost_cotangent ? 1 : 0, MPI.MAX, comm)

if rank == root
    expected_value = serial_value(values, operator)
    finite_difference = serial_finite_difference(values, operator)
    @testset "opaque multistage in-place MPI ($nranks ranks)" begin
        @test value ≈ expected_value atol=2.0e-13 rtol=2.0e-13
        @test global_gradient ≈ finite_difference atol=3.0e-8 rtol=3.0e-8
        @test all_halos_cleared == 1
        @test some_ghost_cotangent == 1
        @test length(tape.stage1_inputs) == local_size
        @test length(tape.stage2_inputs) == local_size
        @test length(tape.stage3_inputs) == local_size
        saved_scalars =
            length(tape.stage1_inputs) +
            3 * length(tape.stage2_inputs) +
            3 * length(tape.stage3_inputs) +
            length(tape.stage3_outputs)
        @test saved_scalars == 8 * local_size
    end
end

MPI.Barrier(comm)
initialized_here && MPI.Finalize()
