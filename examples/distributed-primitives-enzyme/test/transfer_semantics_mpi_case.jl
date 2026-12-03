using Enzyme
using MPI
using SAIGA
using Test

include(joinpath(@__DIR__, "..", "src", "SAIGAOperationBinding.jl"))
using .SAIGAOperationBinding

function halo_energy(operations, field)
    operations.exchange(field)
    local_value = zero(eltype(field))
    for value in field
        local_value += value^2 / 2
    end
    return operations.reduce(local_value)
end

function two_halo_energy(operations, field)
    operations.exchange(field)
    operations.exchange(field)
    local_value = zero(eltype(field))
    for value in field
        local_value += value^2 / 2
    end
    return operations.reduce(local_value)
end

function expected_result(initial_fields, update, repeats)
    nranks = length(initial_fields)
    after = deepcopy(initial_fields)
    for rank in 1:nranks
        left_rank = mod1(rank - 1, nranks)
        right_rank = mod1(rank + 1, nranks)
        from_left = initial_fields[left_rank][3]
        from_right = initial_fields[right_rank][2]
        if update isa SAIGA.OverwriteDestination
            after[rank][1] = from_left
            after[rank][4] = from_right
        else
            after[rank][1] += repeats * from_left
            after[rank][4] += repeats * from_right
        end
    end

    gradients = [zeros(4) for _ in 1:nranks]
    for rank in 1:nranks
        left_rank = mod1(rank - 1, nranks)
        right_rank = mod1(rank + 1, nranks)
        passthrough = update isa SAIGA.AccumulateDestination
        gradients[rank][1] = passthrough ? after[rank][1] : 0.0
        gradients[rank][4] = passthrough ? after[rank][4] : 0.0
        gradients[rank][2] =
            after[rank][2] + repeats * after[left_rank][4]
        gradients[rank][3] =
            after[rank][3] + repeats * after[right_rank][1]
    end
    value = sum(sum(abs2, field) / 2 for field in after)
    return after, gradients, value
end

initialized_here = !MPI.Initialized()
initialized_here && MPI.Init()

world = MPI.COMM_WORLD
rank = MPI.Comm_rank(world)
nranks = MPI.Comm_size(world)
root = 0
runtime = SAIGA.prepare(world)
isolated_communicator =
    MPI.Comm_compare(SAIGA.communicator(runtime), world) == MPI.CONGRUENT
objective_sum = SAIGA.prepare(runtime, SAIGA.AllreduceSum())
overwrite_halo = SAIGA.prepare(
    runtime,
    SAIGA.PeriodicHalo1D(; update=SAIGA.OverwriteDestination()),
)
accumulate_halo = SAIGA.prepare(
    runtime,
    SAIGA.PeriodicHalo1D(; update=SAIGA.AccumulateDestination()),
)

output = SAIGA.output(
    Enzyme.Active,
    SAIGA.SingleReplicated(; seed_rank=root),
)
initial_fields = [
    [-0.4 - 0.1 * r, 0.5 + 0.2 * r, -0.7 + 0.3 * r, 0.9 - 0.15 * r]
    for r in 0:nranks - 1
]

function differentiate_case(f, halo, initial_field)
    field = copy(initial_field)
    dfield = zeros(length(field))
    operations = bind_operations(halo, objective_sum)
    gradients, value = SAIGA.autodiff(
        runtime,
        f,
        output,
        SAIGA.local_argument(Enzyme.Const(operations)),
        SAIGA.partitioned(Enzyme.Duplicated(field, dfield)),
    )
    return field, dfield, gradients, value
end

overwrite_field, doverwrite, overwrite_gradients, overwrite_value =
    differentiate_case(halo_energy, overwrite_halo, initial_fields[rank + 1])
accumulate_field, daccumulate, accumulate_gradients, accumulate_value =
    differentiate_case(halo_energy, accumulate_halo, initial_fields[rank + 1])
double_field, ddouble, double_gradients, double_value =
    differentiate_case(two_halo_energy, accumulate_halo, initial_fields[rank + 1])

overwrite_fields = MPI.Gather(overwrite_field, world; root)
overwrite_shadows = MPI.Gather(doverwrite, world; root)
accumulate_fields = MPI.Gather(accumulate_field, world; root)
accumulate_shadows = MPI.Gather(daccumulate, world; root)
double_fields = MPI.Gather(double_field, world; root)
double_shadows = MPI.Gather(ddouble, world; root)

# Closing a plan invalidates it without affecting sibling plans. Strict runtime
# closure rejects dangling plans so a duplicated communicator cannot disappear
# while prepared operations still reference it.
closed_halo = SAIGA.prepare(runtime, SAIGA.PeriodicHalo1D())
close(closed_halo)
closed_plan_error = try
    SAIGA.ExchangeOperation(closed_halo)(copy(initial_fields[rank + 1]))
    nothing
catch error
    error
end
strict_close_error = try
    close(runtime)
    nothing
catch error
    error
end

if rank == root
    expected_overwrite_fields, expected_overwrite_shadows,
        expected_overwrite_value = expected_result(
            initial_fields,
            SAIGA.OverwriteDestination(),
            1,
        )
    expected_accumulate_fields, expected_accumulate_shadows,
        expected_accumulate_value = expected_result(
            initial_fields,
            SAIGA.AccumulateDestination(),
            1,
        )
    expected_double_fields, expected_double_shadows, expected_double_value =
        expected_result(
            initial_fields,
            SAIGA.AccumulateDestination(),
            2,
        )

    @testset "halo mutation and resource contracts ($nranks ranks)" begin
        @test isolated_communicator
        @test SAIGA.destination_update(SAIGA.PeriodicHalo1D()) isa
            SAIGA.OverwriteDestination
        @test overwrite_fields ≈ reduce(vcat, expected_overwrite_fields)
        @test overwrite_shadows ≈ reduce(vcat, expected_overwrite_shadows)
        @test overwrite_value ≈ expected_overwrite_value
        @test overwrite_gradients[1] === nothing
        @test overwrite_gradients[2] === nothing

        @test accumulate_fields ≈ reduce(vcat, expected_accumulate_fields)
        @test accumulate_shadows ≈ reduce(vcat, expected_accumulate_shadows)
        @test accumulate_value ≈ expected_accumulate_value
        @test accumulate_gradients[1] === nothing
        @test accumulate_gradients[2] === nothing

        @test double_fields ≈ reduce(vcat, expected_double_fields)
        @test double_shadows ≈ reduce(vcat, expected_double_shadows)
        @test double_value ≈ expected_double_value
        @test double_gradients[1] === nothing
        @test double_gradients[2] === nothing

        @test closed_plan_error isa ArgumentError
        @test strict_close_error isa ArgumentError
        @test isopen(runtime)
    end
end

MPI.Barrier(world)
close(overwrite_halo)
close(accumulate_halo)
close(objective_sum)
close(runtime)
runtime_closed = !isopen(runtime)
post_close_error = try
    SAIGA.prepare(runtime, SAIGA.AllreduceSum())
    nothing
catch error
    error
end

tag_runtime = SAIGA.prepare(world; first_tag=MPI.tag_ub() - 2)
tag_limit_error = try
    SAIGA.prepare(tag_runtime, SAIGA.PeriodicHalo1D())
    nothing
catch error
    error
end
close(tag_runtime)

if rank == root
    @testset "closed runtime ($nranks ranks)" begin
        @test runtime_closed
        @test post_close_error isa ArgumentError
        @test tag_limit_error isa ArgumentError
    end
end

MPI.Barrier(world)
initialized_here && MPI.Finalize()
