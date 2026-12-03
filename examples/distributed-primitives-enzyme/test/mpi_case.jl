using Enzyme
using MPI
using SAIGA
using Test

include(joinpath(@__DIR__, "..", "src", "DistributedStencilApplication.jl"))
using .DistributedStencilApplication
include(joinpath(@__DIR__, "..", "src", "SAIGAOperationBinding.jl"))
using .SAIGAOperationBinding

function serial_objective(values, alpha, beta, gamma)
    work = zeros(eltype(values), length(values) + 2)
    for index in eachindex(values)
        value = values[index]
        work[index + 1] = sin(alpha * value) + beta * value^2 + gamma
    end
    work[1] = work[end - 1]
    work[end] = work[2]

    total = zero(eltype(values))
    for index in eachindex(values)
        left = work[index]
        center = work[index + 1]
        right = work[index + 2]
        stencil = center + 0.25 * (left + right)
        total += stencil^2 / 2 + 0.05 * cos(left - right)
    end
    return total
end

function finite_difference_argument(values, alpha, beta, gamma, target; step=1.0e-6)
    if target === :u
        gradient = similar(values)
        for index in eachindex(values)
            plus = copy(values)
            minus = copy(values)
            plus[index] += step
            minus[index] -= step
            gradient[index] = (
                serial_objective(plus, alpha, beta, gamma) -
                serial_objective(minus, alpha, beta, gamma)
            ) / (2 * step)
        end
        return gradient
    elseif target === :alpha
        return (
            serial_objective(values, alpha + step, beta, gamma) -
            serial_objective(values, alpha - step, beta, gamma)
        ) / (2 * step)
    elseif target === :beta
        return (
            serial_objective(values, alpha, beta + step, gamma) -
            serial_objective(values, alpha, beta - step, gamma)
        ) / (2 * step)
    elseif target === :gamma
        return (
            serial_objective(values, alpha, beta, gamma + step) -
            serial_objective(values, alpha, beta, gamma - step)
        ) / (2 * step)
    end
    throw(ArgumentError("unknown target $target"))
end

function composed_reduction_objective(operations, x_local, a_local)
    global_x = operations.reduce(x_local)
    return operations.reduce(a_local * global_x)
end

function replicated_shadow_objective(operations, x_local, parameter)
    return operations.reduce(x_local * parameter[1])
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

values = [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2, 0.35, 0.8, -0.55, 1.3]
length(values) % nranks == 0 || error("global length must divide the rank count")
local_size = length(values) ÷ nranks
first_global = rank * local_size + 1
u = values[first_global:first_global + local_size - 1]
alpha, beta, gamma = 0.8, -0.2, 0.15

# All four numerical inputs active. `work` is internally active but is not a
# requested derivative target; it is fully overwritten by the application.
work = fill(NaN, local_size + 2)
dwork = zeros(local_size + 2)
du = zeros(local_size)
gradients, value = SAIGA.autodiff(
    runtime,
    objective!,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.workspace(Enzyme.Duplicated(work, dwork)),
    SAIGA.partitioned(Enzyme.Duplicated(u, du)),
    SAIGA.replicated(Enzyme.Active(alpha)),
    SAIGA.replicated(Enzyme.Active(beta)),
    SAIGA.replicated(Enzyme.Active(gamma)),
)
global_du = MPI.Gather(du, comm; root)

# A different activity mask uses the same application and primitive rules.
masked_work = similar(work)
masked_dwork = zeros(length(work))
masked_du = zeros(length(u))
masked_gradients, masked_value = SAIGA.autodiff(
    runtime,
    objective!,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.workspace(Enzyme.Duplicated(masked_work, masked_dwork)),
    SAIGA.partitioned(Enzyme.Duplicated(u, masked_du)),
    SAIGA.replicated(Enzyme.Active(alpha)),
    SAIGA.replicated(Enzyme.Const(beta)),
    SAIGA.replicated(Enzyme.Const(gamma)),
)
masked_global_du = MPI.Gather(masked_du, comm; root)

# Duplicated shadows are accumulators. This checks the partitioned field path.
initial_contribution = 0.125
accumulated_work = similar(work)
accumulated_dwork = zeros(length(work))
accumulated_du = fill(initial_contribution, length(u))
_, accumulated_value = SAIGA.autodiff(
    runtime,
    objective!,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.workspace(Enzyme.Duplicated(accumulated_work, accumulated_dwork)),
    SAIGA.partitioned(Enzyme.Duplicated(u, accumulated_du)),
    SAIGA.replicated(Enzyme.Const(alpha)),
    SAIGA.replicated(Enzyme.Const(beta)),
    SAIGA.replicated(Enzyme.Const(gamma)),
)
accumulated_global_du = MPI.Gather(accumulated_du, comm; root)

# A reduction used in the middle of a program must collect every downstream
# cotangent, not only the seed that belongs to the final logical output.
composition_x = 0.5 + rank
composition_a = 2.0 + rank
composition_output = SAIGA.output(
    Enzyme.Active,
    SAIGA.SingleReplicated(; seed_rank=nranks - 1),
)
composition_gradients, composition_value = SAIGA.autodiff(
    runtime,
    composed_reduction_objective,
    composition_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.partitioned(Enzyme.Active(composition_x)),
    SAIGA.partitioned(Enzyme.Const(composition_a)),
)
composition_dx = MPI.Gather([composition_gradients[2]], comm; root)

# Replicated shadows are accumulators. Only the new rank-local contribution is
# reduced; a pre-existing completed gradient must not be multiplied by nranks.
shadow_baseline = 0.375
replicated_parameter = [0.4]
replicated_shadow = [shadow_baseline]
replicated_gradients, replicated_value = SAIGA.autodiff(
    runtime,
    replicated_shadow_objective,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.partitioned(Enzyme.Const(composition_x)),
    SAIGA.replicated(Enzyme.Duplicated(
        replicated_parameter,
        replicated_shadow,
    )),
)
all_replicated_shadows = MPI.Gather(copy(replicated_shadow), comm; root)

invalid_seed_error = try
    SAIGA.autodiff(
        runtime,
        replicated_shadow_objective,
        SAIGA.output(
            Enzyme.Active,
            SAIGA.SingleReplicated(; seed_rank=nranks),
        ),
        SAIGA.local_argument(Enzyme.Const(operations)),
        SAIGA.partitioned(Enzyme.Const(composition_x)),
        SAIGA.replicated(Enzyme.Const(replicated_parameter)),
    )
    nothing
catch error
    error
end

if rank == root
    expected_value = serial_objective(values, alpha, beta, gamma)
    expected_du = finite_difference_argument(values, alpha, beta, gamma, :u)
    expected_alpha = finite_difference_argument(values, alpha, beta, gamma, :alpha)
    expected_beta = finite_difference_argument(values, alpha, beta, gamma, :beta)
    expected_gamma = finite_difference_argument(values, alpha, beta, gamma, :gamma)
    expected_composition_dx =
        nranks * 2.0 + nranks * (nranks - 1) / 2
    expected_composition_value =
        (nranks * 0.5 + nranks * (nranks - 1) / 2) *
        expected_composition_dx
    expected_replicated_value =
        0.4 * (nranks * 0.5 + nranks * (nranks - 1) / 2)
    expected_replicated_shadow =
        shadow_baseline + nranks * 0.5 + nranks * (nranks - 1) / 2

    @testset "direct Enzyme over SAIGA primitives ($nranks ranks)" begin
        @test value ≈ expected_value atol=2.0e-13 rtol=2.0e-13
        @test global_du ≈ expected_du atol=5.0e-8 rtol=5.0e-8
        @test gradients isa Tuple
        @test gradients[1] === nothing
        @test gradients[2] === nothing
        @test gradients[3] === nothing
        @test gradients[4] ≈ expected_alpha atol=5.0e-8 rtol=5.0e-8
        @test gradients[5] ≈ expected_beta atol=5.0e-8 rtol=5.0e-8
        @test gradients[6] ≈ expected_gamma atol=5.0e-8 rtol=5.0e-8
        @test all(iszero, dwork)

        @test masked_value ≈ value atol=2.0e-13 rtol=2.0e-13
        @test masked_global_du ≈ global_du atol=2.0e-13 rtol=2.0e-13
        @test masked_gradients[4] ≈ expected_alpha atol=5.0e-8 rtol=5.0e-8
        @test masked_gradients[5] === nothing
        @test masked_gradients[6] === nothing
        @test all(iszero, masked_dwork)

        @test accumulated_value ≈ value atol=2.0e-13 rtol=2.0e-13
        @test accumulated_global_du .- initial_contribution ≈
            global_du atol=2.0e-13 rtol=2.0e-13
        @test all(iszero, accumulated_dwork)

        @test composition_value ≈ expected_composition_value
        @test composition_dx ≈ fill(expected_composition_dx, nranks)
        @test composition_gradients[3] === nothing

        @test replicated_value ≈ expected_replicated_value
        @test all_replicated_shadows ≈
            fill(expected_replicated_shadow, nranks)
        @test replicated_gradients[3] === nothing
        @test invalid_seed_error isa ArgumentError
    end
end

MPI.Barrier(comm)
close(plans.halo)
close(plans.objective_sum)
close(runtime)
initialized_here && MPI.Finalize()
