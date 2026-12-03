module SAIGAMPIExt

using SAIGA
using MPI

"""MPI execution state. It is always passed to Enzyme as a constant."""
mutable struct MPIRuntime{C} <: SAIGA.AbstractRuntime
    comm::C
    next_tag::Int
    diagnostics::Symbol
    owns_comm::Bool
    open::Bool
    open_plans::Int
end

struct HaloBufferSet{SL,SR,RL,RR}
    field_type::DataType
    adapter_type::DataType
    send_left::SL
    send_right::SR
    recv_left::RL
    recv_right::RR
end

mutable struct MPIHaloPairPlan{R,U,F} <: SAIGA.AbstractPreparedOperation
    runtime::R
    left_rank::Int
    right_rank::Int
    forward_tags::Tuple{Int,Int}
    reverse_tags::Tuple{Int,Int}
    update::U
    faces::F
    buffers::Any
    open::Bool
    active::Bool
    operation_count::Int
end

mutable struct MPIGlobalSumPlan{R} <: SAIGA.AbstractPreparedOperation
    runtime::R
    open::Bool
end

function SAIGA.prepare(
    comm::MPI.Comm;
    diagnostics::Symbol=:strict,
    first_tag::Int=4100,
    duplicate_communicator::Bool=true,
)
    MPI.Comm_size(comm) > 0 || throw(ArgumentError(
        "communicator must contain a rank",
    ))
    diagnostics in (:strict, :basic, :off) || throw(ArgumentError(
        "diagnostics must be :strict, :basic, or :off",
    ))
    0 <= first_tag <= MPI.tag_ub() || throw(ArgumentError(
        "first MPI tag $first_tag is outside 0:$(MPI.tag_ub())",
    ))
    runtime_comm = duplicate_communicator ? MPI.Comm_dup(comm) : comm
    return MPIRuntime(
        runtime_comm,
        first_tag,
        diagnostics,
        duplicate_communicator,
        true,
        0,
    )
end

function assert_open(runtime::MPIRuntime)
    Base.isopen(runtime) || throw(ArgumentError("MPI runtime is closed"))
    return nothing
end

function assert_open(plan::SAIGA.AbstractPreparedOperation)
    Base.isopen(plan) || throw(ArgumentError("prepared MPI operation is closed"))
    return nothing
end

Base.isopen(runtime::MPIRuntime) = runtime.open
Base.isopen(plan::MPIHaloPairPlan) = plan.open && Base.isopen(plan.runtime)
Base.isopen(plan::MPIGlobalSumPlan) = plan.open && Base.isopen(plan.runtime)

function Base.close(runtime::MPIRuntime)
    runtime.open || return nothing
    if runtime.diagnostics === :strict
        maximum_open_plans = MPI.Allreduce(
            runtime.open_plans,
            MPI.MAX,
            runtime.comm,
        )
        maximum_open_plans == 0 || throw(ArgumentError(
            "cannot close MPI runtime while any rank has open prepared operations",
        ))
    end
    if runtime.owns_comm && !MPI.Finalized()
        MPI.free(runtime.comm)
    end
    runtime.open = false
    return nothing
end

function release_plan!(plan)
    plan.open || return nothing
    plan.active && throw(ArgumentError(
        "cannot close a prepared operation during an active communication epoch",
    ))
    plan.open = false
    plan.buffers = nothing
    plan.runtime.open_plans -= 1
    return nothing
end

Base.close(plan::MPIHaloPairPlan) = release_plan!(plan)

function Base.close(plan::MPIGlobalSumPlan)
    plan.open || return nothing
    plan.open = false
    plan.runtime.open_plans -= 1
    return nothing
end

function register_plan!(runtime::MPIRuntime, plan)
    runtime.open_plans += 1
    return plan
end

function allocate_tags!(runtime::MPIRuntime)
    assert_open(runtime)
    first = runtime.next_tag
    first + 3 <= MPI.tag_ub() || throw(ArgumentError(
        "four tags requested from $first, but MPI_TAG_UB is $(MPI.tag_ub())",
    ))
    runtime.next_tag += 4
    return (first, first + 1), (first + 2, first + 3)
end

update_code(::SAIGA.OverwriteDestination) = 1
update_code(::SAIGA.AccumulateDestination) = 2

function validate_update(runtime::MPIRuntime, update)
    code = update_code(update)
    minimum_code = MPI.Allreduce(code, MPI.MIN, runtime.comm)
    maximum_code = MPI.Allreduce(code, MPI.MAX, runtime.comm)
    minimum_code == maximum_code || throw(ArgumentError(
        "all ranks must prepare a halo with the same destination update",
    ))
    return nothing
end

function SAIGA.prepare(runtime::MPIRuntime, specification::SAIGA.PeriodicHalo1D)
    assert_open(runtime)
    update = SAIGA.destination_update(specification)
    validate_update(runtime, update)
    rank = MPI.Comm_rank(runtime.comm)
    nranks = MPI.Comm_size(runtime.comm)
    forward_tags, reverse_tags = allocate_tags!(runtime)
    plan = MPIHaloPairPlan(
        runtime,
        mod(rank - 1, nranks),
        mod(rank + 1, nranks),
        forward_tags,
        reverse_tags,
        update,
        (SAIGA.LeftFace(), SAIGA.RightFace()),
        nothing,
        true,
        false,
        0,
    )
    return register_plan!(runtime, plan)
end

function SAIGA.prepare(runtime::MPIRuntime, ::SAIGA.AllreduceSum)
    assert_open(runtime)
    return register_plan!(runtime, MPIGlobalSumPlan(runtime, true))
end

function SAIGA.communicator(runtime::MPIRuntime)
    assert_open(runtime)
    return runtime.comm
end

function SAIGA.communicator(plan::MPIHaloPairPlan)
    assert_open(plan)
    return SAIGA.communicator(plan.runtime)
end

function SAIGA.communicator(plan::MPIGlobalSumPlan)
    assert_open(plan)
    return SAIGA.communicator(plan.runtime)
end

function allocate_buffers(adapter, field, faces)
    left, right = faces
    return HaloBufferSet(
        typeof(field),
        typeof(adapter),
        SAIGA.communication_buffer(adapter, field, left),
        SAIGA.communication_buffer(adapter, field, right),
        SAIGA.communication_buffer(adapter, field, left),
        SAIGA.communication_buffer(adapter, field, right),
    )
end

function buffers_for!(plan::MPIHaloPairPlan, adapter, field)
    buffers = plan.buffers
    if buffers === nothing
        buffers = allocate_buffers(adapter, field, plan.faces)
        plan.buffers = buffers
    elseif buffers.field_type !== typeof(field) ||
           buffers.adapter_type !== typeof(adapter)
        throw(ArgumentError(
            "a prepared halo cannot be reused with a different field or adapter type",
        ))
    end
    return buffers
end

function begin_operation!(plan::MPIHaloPairPlan)
    assert_open(plan)
    plan.active && throw(ArgumentError(
        "concurrent/reentrant use of one blocking halo plan is unsupported",
    ))
    plan.active = true
    return nothing
end

function end_operation!(plan::MPIHaloPairPlan)
    plan.operation_count += 1
    plan.active = false
    return nothing
end

function apply_received!(
    ::SAIGA.OverwriteDestination,
    adapter,
    field,
    face,
    buffer,
)
    return SAIGA.unpack_ghost_copy!(adapter, field, face, buffer)
end

function apply_received!(
    ::SAIGA.AccumulateDestination,
    adapter,
    field,
    face,
    buffer,
)
    return SAIGA.unpack_ghost_add!(adapter, field, face, buffer)
end

function finish_ghost_reverse!(
    ::SAIGA.OverwriteDestination,
    adapter,
    shadow,
    left,
    right,
)
    SAIGA.clear_ghost_shadow!(adapter, shadow, left)
    SAIGA.clear_ghost_shadow!(adapter, shadow, right)
    return shadow
end

finish_ghost_reverse!(
    ::SAIGA.AccumulateDestination,
    adapter,
    shadow,
    left,
    right,
) = shadow

"""Forward semantic transfer: owned boundary values are copied to ghosts."""
@noinline function SAIGA.exchange!(plan::MPIHaloPairPlan, field)
    begin_operation!(plan)
    try
        adapter = SAIGA.field_adapter(field)
        SAIGA.validate_field(adapter, field)
        left, right = plan.faces
        buffers = buffers_for!(plan, adapter, field)
        SAIGA.pack_owned!(buffers.send_left, adapter, field, left)
        SAIGA.pack_owned!(buffers.send_right, adapter, field, right)

        tag_to_left, tag_to_right = plan.forward_tags
        comm = plan.runtime.comm
        requests = MPI.Request[
            MPI.Irecv!(buffers.recv_left, plan.left_rank, tag_to_right, comm),
            MPI.Irecv!(buffers.recv_right, plan.right_rank, tag_to_left, comm),
            MPI.Isend(buffers.send_left, plan.left_rank, tag_to_left, comm),
            MPI.Isend(buffers.send_right, plan.right_rank, tag_to_right, comm),
        ]
        MPI.Waitall!(requests)
        apply_received!(
            plan.update,
            adapter,
            field,
            left,
            buffers.recv_left,
        )
        apply_received!(
            plan.update,
            adapter,
            field,
            right,
            buffers.recv_right,
        )
        return nothing
    finally
        end_operation!(plan)
    end
end

"""Transpose transfer: ghost cotangents are added back to their owners."""
function SAIGA.reverse_exchange!(plan::MPIHaloPairPlan, shadow)
    begin_operation!(plan)
    try
        adapter = SAIGA.field_adapter(shadow)
        SAIGA.validate_field(adapter, shadow)
        left, right = plan.faces
        buffers = buffers_for!(plan, adapter, shadow)
        SAIGA.pack_ghost_shadow!(buffers.send_left, adapter, shadow, left)
        SAIGA.pack_ghost_shadow!(buffers.send_right, adapter, shadow, right)

        tag_to_left, tag_to_right = plan.reverse_tags
        comm = plan.runtime.comm
        requests = MPI.Request[
            MPI.Irecv!(buffers.recv_left, plan.left_rank, tag_to_right, comm),
            MPI.Irecv!(buffers.recv_right, plan.right_rank, tag_to_left, comm),
            MPI.Isend(buffers.send_left, plan.left_rank, tag_to_left, comm),
            MPI.Isend(buffers.send_right, plan.right_rank, tag_to_right, comm),
        ]
        MPI.Waitall!(requests)
        SAIGA.unpack_owned_add!(adapter, shadow, left, buffers.recv_left)
        SAIGA.unpack_owned_add!(adapter, shadow, right, buffers.recv_right)
        finish_ghost_reverse!(
            plan.update,
            adapter,
            shadow,
            left,
            right,
        )
        return shadow
    finally
        end_operation!(plan)
    end
end

"""Return one replicated copy of a global scalar sum."""
@noinline function SAIGA.global_sum(plan::MPIGlobalSumPlan, local_value::T)::T where {T<:Number}
    assert_open(plan)
    return MPI.Allreduce(local_value, MPI.SUM, plan.runtime.comm)
end

include("CartesianMPI.jl")

end # module
