using Enzyme
using MPI
using SAIGA
using Test

# Integration dependency order:
# Application modules load independently; integration supplies adapters and operations.
include(joinpath(@__DIR__, "..", "src", "UserDefinedField.jl"))
using .UserDefinedField

include(joinpath(@__DIR__, "..", "src", "UserDefinedFieldSAIGAAdapter.jl"))
using .UserDefinedFieldSAIGAAdapter

include(joinpath(@__DIR__, "..", "src", "UserDefinedFieldApplication.jl"))
using .UserDefinedFieldApplication
include(joinpath(@__DIR__, "..", "src", "SAIGAOperationBinding.jl"))
using .SAIGAOperationBinding

function serial_objective(values, alpha)
    work = @. sin(alpha * values) + 0.5 * values^2
    value = zero(eltype(values))
    for index in eachindex(values)
        left = work[mod1(index - 1, length(work))]
        center = work[index]
        right = work[mod1(index + 1, length(work))]
        stencil = center + 0.25 * (left + right)
        value += stencil^2 / 2
    end
    return value
end

function finite_difference_input(values, alpha; step=1.0e-6)
    gradient = similar(values)
    for index in eachindex(values)
        plus = copy(values)
        minus = copy(values)
        plus[index] += step
        minus[index] -= step
        gradient[index] = (
            serial_objective(plus, alpha) -
            serial_objective(minus, alpha)
        ) / (2 * step)
    end
    return gradient
end

function finite_difference_alpha(values, alpha; step=1.0e-6)
    return (
        serial_objective(values, alpha + step) -
        serial_objective(values, alpha - step)
    ) / (2 * step)
end

initialized_here = !MPI.Initialized()
initialized_here && MPI.Init()

comm = MPI.COMM_WORLD
rank = MPI.Comm_rank(comm)
nranks = MPI.Comm_size(comm)
root = 0
runtime = SAIGA.prepare(comm)
plans = (
    halo = SAIGA.prepare(runtime, SAIGA.PeriodicHalo1D()),
    objective_sum = SAIGA.prepare(runtime, SAIGA.AllreduceSum()),
)
operations = bind_operations(plans.halo, plans.objective_sum)
objective_output = SAIGA.output(
    Enzyme.Active,
    SAIGA.SingleReplicated(; seed_rank=root),
)

global_values = [
    0.2, -0.3, 0.7, 1.1, -0.4, 0.6,
    0.9, -1.2, 0.35, 0.8, -0.55, 1.3,
]
length(global_values) % nranks == 0 || error(
    "global length must divide the rank count",
)
local_size = length(global_values) ÷ nranks
first_global = rank * local_size + 1
local_values = global_values[first_global:first_global + local_size - 1]
alpha = 0.8

# `MiniField` is application-owned and deliberately is not an AbstractArray.
input_storage = fill(NaN, local_size + 2)
input_storage[2:end - 1] .= local_values
input = MiniField(input_storage, local_size)
work = MiniField(fill(NaN, local_size + 2), local_size)

# SAIGA asks the registered adapter to construct and initialize shadows.
dinput = SAIGA.shadow_like(input)
dwork = SAIGA.shadow_like(work)
SAIGA.zero_shadow!(dinput)
SAIGA.zero_shadow!(dwork)

gradients, value = SAIGA.autodiff(
    runtime,
    objective!,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.workspace(Enzyme.Duplicated(work, dwork)),
    SAIGA.partitioned(Enzyme.Duplicated(input, dinput)),
    SAIGA.replicated(Enzyme.Active(alpha)),
)

global_dinput = MPI.Gather(copy(owned_view(dinput)), comm; root)

if rank == root
    expected_value = serial_objective(global_values, alpha)
    expected_dinput = finite_difference_input(global_values, alpha)
    expected_dalpha = finite_difference_alpha(global_values, alpha)

    @testset "user-defined field adapter ($nranks ranks)" begin
        @test !(MiniField <: AbstractArray)
        @test SAIGA.field_adapter(input) isa
            UserDefinedFieldSAIGAAdapter.MiniFieldAdapter
        @test value ≈ expected_value atol=2.0e-13 rtol=2.0e-13
        @test global_dinput ≈ expected_dinput atol=5.0e-8 rtol=5.0e-8
        @test gradients[1] === nothing
        @test gradients[2] === nothing
        @test gradients[3] === nothing
        @test gradients[4] ≈ expected_dalpha atol=5.0e-8 rtol=5.0e-8
        @test all(iszero, dwork.storage)
        @test iszero(dinput.storage[1])
        @test iszero(dinput.storage[end])
    end
end

MPI.Barrier(comm)
close(plans.halo)
close(plans.objective_sum)
close(runtime)
initialized_here && MPI.Finalize()
