using Enzyme, MPI, SAIGA, Test

function fixed_field_objective(operations, field, scale)
    operations.exchange(field)
    total = operations.reduce(sum(field))
    return scale * total
end

function energy(operations, field)
    operations.exchange(field)
    return operations.reduce(sum(abs2, field) / 2)
end

# Low-level spelling is retained as an independent regression path.
function primitive_energy(plans, field)
    SAIGA.exchange!(plans.halo, field)
    return SAIGA.global_sum(plans.reduction, sum(abs2, field) / 2)
end

MPI.Init()
runtime = SAIGA.prepare(MPI.COMM_WORLD)
rank = MPI.Comm_rank(MPI.COMM_WORLD)
nranks = MPI.Comm_size(MPI.COMM_WORLD)
plans = (
    halo=SAIGA.prepare(runtime, SAIGA.PeriodicHalo1D()),
    reduction=SAIGA.prepare(runtime, SAIGA.AllreduceSum()),
)
operations = (
    exchange=SAIGA.ExchangeOperation(plans.halo),
    reduce=SAIGA.AllreduceSumOperation(plans.reduction),
)

# Constant field and constant reduction result must remain usable beside an
# active argument; no shadow or reverse exchange is required for the field.
field = [0.0, Float64(rank + 1), Float64(rank + 2), 0.0]
gradients, value = SAIGA.autodiff(
    runtime, fixed_field_objective,
    SAIGA.output(Enzyme.Active, SAIGA.SingleReplicated(seed_rank=nranks - 1)),
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.partitioned(Enzyme.Const(field)),
    SAIGA.replicated(Enzyme.Active(0.5)),
)
expected_total = 2.0 * nranks * (nranks + 2)

# Direct Enzyme callers own their seed policy. Here a rank-local constant
# weight seeds exactly one copy of the replicated objective.
weighted(f, ops, x, weight) = weight * f(ops, x)
seed = rank == nranks - 1 ? 1.0 : 0.0
direct_field = [0.0, Float64(rank + 1), Float64(rank + 2), 0.0]
direct_shadow = zeros(4)
Enzyme.autodiff(
    Enzyme.Reverse, weighted, Enzyme.Active,
    Enzyme.Const(energy), Enzyme.Const(operations),
    Enzyme.DuplicatedNoNeed(direct_field, direct_shadow), Enzyme.Const(seed),
)
primitive_field = [0.0, Float64(rank + 1), Float64(rank + 2), 0.0]
primitive_shadow = zeros(4)
Enzyme.autodiff(
    Enzyme.Reverse, weighted, Enzyme.Active,
    Enzyme.Const(primitive_energy), Enzyme.Const(plans),
    Enzyme.DuplicatedNoNeed(primitive_field, primitive_shadow), Enzyme.Const(seed),
)
expected_shadow = [0.0, 2.0 * (rank + 1), 2.0 * (rank + 2), 0.0]
checks = [
    isapprox(value, 0.5 * expected_total),
    isapprox(gradients[3], expected_total),
    gradients[2] === nothing,
    isapprox(direct_shadow, expected_shadow),
    isapprox(primitive_shadow, expected_shadow),
    isapprox(direct_shadow, primitive_shadow),
]
all_checks = MPI.Allreduce(Int.(checks), MPI.MIN, MPI.COMM_WORLD)
if rank == 0
    @testset "callable activity and direct Enzyme ($nranks ranks)" begin
        for result in all_checks
            @test result == 1
        end
    end
end

close(plans.halo)
close(plans.reduction)
close(runtime)
MPI.Finalize()
