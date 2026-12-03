# Included by SAIGAMPIExt. Geometry chooses routes/faces; the existing pair
# transfer implements copy/add/transpose and owns all MPI requests.
mutable struct MPIHalo2DPlan{R,P,F,A} <: SAIGA.AbstractPreparedOperation
    runtime::R
    pairs::P
    coordinates::NTuple{2,Int}
    shape::NTuple{2,Int}
    components::Tuple{Vararg{Int}}
    open::Bool
    active::Bool
end

Base.isopen(plan::MPIHalo2DPlan) =
    plan.open && isopen(plan.runtime) && all(isopen, plan.pairs)

function Base.close(plan::MPIHalo2DPlan)
    plan.open || return nothing
    plan.active && throw(ArgumentError("cannot close an active Cartesian halo"))
    foreach(close, plan.pairs)
    plan.open = false
    return nothing
end

function SAIGA.communicator(plan::MPIHalo2DPlan)
    assert_open(plan)
    return SAIGA.communicator(plan.runtime)
end

SAIGA.cartesian_coordinates(plan::MPIHalo2DPlan) = plan.coordinates

function collective_check(runtime, valid, message)
    MPI.Allreduce(Int(valid), MPI.MIN, runtime.comm) == 1 ||
        throw(ArgumentError(message))
    return nothing
end

function SAIGA.prepare(runtime::MPIRuntime, spec::SAIGA.PeriodicHalo2D, field)
    assert_open(runtime)
    grid = spec.process_grid
    signature = [grid[1], grid[2], update_code(spec.update), runtime.next_tag]
    collective_check(runtime,
        MPI.Allreduce(signature, MPI.MIN, runtime.comm) ==
        MPI.Allreduce(signature, MPI.MAX, runtime.comm),
        "all ranks must use the same 2D grid, update, and tag allocator state")
    nranks = MPI.Comm_size(runtime.comm)
    collective_check(runtime,
        all(>(0), grid) && prod(big.(grid)) == nranks,
        "positive process grid dimensions must multiply to communicator size")
    collective_check(runtime, runtime.next_tag <= MPI.tag_ub() - 7,
        "a 2D halo requires eight available MPI tags")

    rank = MPI.Comm_rank(runtime.comm)
    px, py = grid
    cx, cy = mod(rank, px), rank ÷ px
    neighbors = ((mod(cx - 1, px) + px * cy, mod(cx + 1, px) + px * cy),
                 (cx + px * mod(cy - 1, py), cx + px * mod(cy + 1, py)))
    faces = ((SAIGA.AxisFace{1,-1}(), SAIGA.AxisFace{1,1}()),
             (SAIGA.AxisFace{2,-1}(), SAIGA.AxisFace{2,1}()))

    # Validation/allocation precedes posting any point-to-point requests.
    # A failure on one rank is reported collectively, not a hang at its peers.
    adapter = nothing
    shape = (0, 0)
    components = ()
    buffers = nothing
    valid = try
        adapter = SAIGA.field_adapter(field)
        SAIGA.validate_field(adapter, field)
        shape = SAIGA.owned_shape(adapter, field)
        shape isa NTuple{2,Int} && all(>(0), shape) ||
            throw(ArgumentError("owned_shape must be two positive Ints"))
        components = SAIGA.component_shape(adapter, field)
        components isa Tuple{Vararg{Int}} && all(>(0), components) ||
            throw(ArgumentError("component_shape must be a tuple of positive Ints, or ()"))
        component_count = prod(big.(components); init=big(1))
        all(n -> component_count*n <= typemax(Int), shape) ||
            throw(ArgumentError("face component count overflows Int"))
        buffers = map(face_pair -> allocate_buffers(adapter, field, face_pair), faces)
        all(enumerate(buffers)) do (axis, b)
            all(x -> x isa Vector{Float64} && length(x) == component_count*shape[3 - axis],
                (b.send_left, b.send_right, b.recv_left, b.recv_right))
        end
    catch
        false
    end
    collective_check(runtime, valid,
        "2D adapter needs valid owned/component shapes and CPU Float64 buffers of matching lengths")
    # Establish a common arity before reducing variable-length component metadata.
    ndim = length(components)
    collective_check(runtime, MPI.Allreduce(ndim, MPI.MIN, runtime.comm) ==
        MPI.Allreduce(ndim, MPI.MAX, runtime.comm),
        "all ranks must use the same component shape")
    if ndim > 0
        dims = collect(components)
        collective_check(runtime, MPI.Allreduce(dims, MPI.MIN, runtime.comm) ==
            MPI.Allreduce(dims, MPI.MAX, runtime.comm),
            "all ranks must use the same component shape, not only the same count")
    end
    shapes = MPI.Allgather(collect(shape), runtime.comm)
    compatible = all(1:2) do axis
        all(neighbors[axis]) do peer
            shapes[2 * peer + 3 - axis] == shape[3 - axis]
        end
    end
    collective_check(runtime, compatible, "neighboring 2D faces have different lengths")

    pairs = ntuple(2) do axis
        forward_tags, reverse_tags = allocate_tags!(runtime)
        pair = MPIHaloPairPlan(runtime, neighbors[axis]..., forward_tags,
            reverse_tags, spec.update, faces[axis], buffers[axis], true, false, 0)
        register_plan!(runtime, pair)
    end
    return MPIHalo2DPlan{typeof(runtime),typeof(pairs),typeof(field),typeof(adapter)}(
        runtime, pairs, (cx, cy), shape, components, true, false)
end

function validate_cartesian_field(plan::MPIHalo2DPlan{R,P,F,A}, field) where {R,P,F,A}
    valid = try
        adapter = SAIGA.field_adapter(field)
        SAIGA.validate_field(adapter, field)
        typeof(field) === F && typeof(adapter) === A &&
            SAIGA.owned_shape(adapter, field) == plan.shape &&
            SAIGA.component_shape(adapter, field) == plan.components
    catch
        false
    end
    collective_check(plan.runtime, valid,
        "a prepared 2D halo requires the original field type, adapter, local and component shapes")
    return nothing
end

@noinline function SAIGA.exchange!(plan::MPIHalo2DPlan, field)
    assert_open(plan)
    plan.active && throw(ArgumentError("reentrant Cartesian halo is unsupported"))
    validate_cartesian_field(plan, field)
    plan.active = true
    try
        foreach(pair -> SAIGA.exchange!(pair, field), plan.pairs)
    finally
        plan.active = false
    end
    return nothing
end

function SAIGA.reverse_exchange!(plan::MPIHalo2DPlan, shadow)
    assert_open(plan)
    plan.active && throw(ArgumentError("reentrant Cartesian halo is unsupported"))
    validate_cartesian_field(plan, shadow)
    plan.active = true
    try
        # Reverse the forward composition, even though these face-only regions
        # are disjoint. Corner/staged halos will need a separate specification.
        foreach(pair -> SAIGA.reverse_exchange!(pair, shadow), reverse(plan.pairs))
    finally
        plan.active = false
    end
    return shadow
end
