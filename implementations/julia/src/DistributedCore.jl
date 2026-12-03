export AbstractRuntime,
       AbstractPreparedOperation,
       PeriodicHalo1D,
       DestinationUpdate,
       OverwriteDestination,
       AccumulateDestination,
       destination_update,
       AllreduceSum,
       GlobalSum,
       prepare,
       exchange!,
       reverse_exchange!,
       global_sum,
       ExchangeOperation,
       AllreduceSumOperation,
       communicator,
       AbstractOutputSemantics,
       SingleReplicated,
       DistributedOutput,
       output,
       output_activity,
       output_semantics,
       seed_rank,
       AbstractFieldAdapter,
       ContiguousVectorAdapter,
       FieldFace,
       LeftFace,
       RightFace,
       field_adapter,
       validate_field,
       shadow_like,
       zero_shadow!,
       communication_shadow,
       communication_storage_disjoint,
       communication_buffer,
       pack_owned!,
       unpack_ghost_copy!,
       unpack_ghost_add!,
       pack_ghost_shadow!,
       unpack_owned_add!,
       clear_ghost_shadow!,
       Ownership,
       Partitioned,
       Replicated,
       LocalOnly,
       ArgumentRole,
       RequestedInput,
       Workspace,
       OperationBundle,
       DistributedArgument,
       partitioned,
       replicated,
       local_argument,
       workspace,
       annotation,
       autodiff,
       reduce_replicated

# ---------------------------------------------------------------------------
# Prepared distributed operations
# ---------------------------------------------------------------------------

"""Backend-owned collective runtime. Runtime objects never carry cotangents."""
abstract type AbstractRuntime end

"""A communication or reduction operation prepared for a concrete runtime."""
abstract type AbstractPreparedOperation end

"""How a transfer combines a received value with its destination region."""
abstract type DestinationUpdate end

"""The received value replaces the destination's previous value."""
struct OverwriteDestination <: DestinationUpdate end

"""The received value is added to the destination's previous value."""
struct AccumulateDestination <: DestinationUpdate end

"""
Specification for a periodic one-dimensional nearest-neighbor halo.

The communication route and the mutation meaning are independent. The default
is the conventional halo update `ghost = received`; use
`PeriodicHalo1D(; update=AccumulateDestination())` for
`ghost += received`.
"""
struct PeriodicHalo1D{U<:DestinationUpdate}
    update::U
end

PeriodicHalo1D(; update::DestinationUpdate=OverwriteDestination()) =
    PeriodicHalo1D(update)

destination_update(specification::PeriodicHalo1D) = specification.update

"""Specification for an all-reduce sum with one replicated result per rank."""
struct AllreduceSum end

"""
Legacy spelling of `AllreduceSum`.

The former `root` keyword mixed the all-reduce transpose with the final
objective seed policy. Use `AllreduceSum()` and describe the final output with
`output(Enzyme.Active, SingleReplicated(; seed_rank=...))` instead.
"""
function GlobalSum(; root::Int=0)
    Base.depwarn(
        "GlobalSum(; root=$root) is deprecated; use AllreduceSum() and " *
        "SingleReplicated(; seed_rank=$root)",
        :GlobalSum,
    )
    return AllreduceSum()
end

"""Prepare either a runtime or an operation. Implemented by backend extensions."""
function prepare end

"""Apply a prepared semantic transfer."""
function exchange! end

"""Apply the transpose of a prepared semantic transfer to a cotangent."""
function reverse_exchange! end

"""Apply a prepared all-reduce sum. Final-output seed policy is independent."""
function global_sum end

"""
Callable capability that applies `exchange!(plan, field)`.

The integration layer owns and closes `plan`; this wrapper borrows it. Pass
operation bundles to AD as constants. Applications only call `op(field)`.
"""
struct ExchangeOperation{P<:AbstractPreparedOperation}
    plan::P
end

@noinline (op::ExchangeOperation)(field) = exchange!(op.plan, field)

"""Borrowed callable all-reduce capability, independent of final-output seeds."""
struct AllreduceSumOperation{P<:AbstractPreparedOperation}
    plan::P
end

@noinline (op::AllreduceSumOperation)(value) = global_sum(op.plan, value)

"""Return the communicator associated with a runtime."""
function communicator end

# ---------------------------------------------------------------------------
# Return activity and distributed output semantics
# ---------------------------------------------------------------------------

"""Meaning of the value returned by the differentiated application."""
abstract type AbstractOutputSemantics end

"""
A value replicated on every rank that represents one logical output.

`seed_rank` selects the sole rank whose Enzyme return seed is allowed to enter
the distributed reverse pass. This policy belongs to the application output
boundary, not to any reduction primitive used inside the application.
"""
struct SingleReplicated <: AbstractOutputSemantics
    seed_rank::Int
end

SingleReplicated(; seed_rank::Int=0) = SingleReplicated(seed_rank)

"""An Enzyme return activity paired with independent output semantics."""
struct DistributedOutput{A,S<:AbstractOutputSemantics}
    activity::A
    semantics::S
end

output(activity, semantics::AbstractOutputSemantics) =
    DistributedOutput(activity, semantics)
output_activity(specification::DistributedOutput) = specification.activity
output_semantics(specification::DistributedOutput) = specification.semantics
seed_rank(semantics::SingleReplicated) = semantics.seed_rank

# ---------------------------------------------------------------------------
# User-defined field adapter
# ---------------------------------------------------------------------------

"""Storage/cotangent movement contract for one application-owned field type."""
abstract type AbstractFieldAdapter end

"""Default adapter for `[left ghost, owned..., right ghost]` vectors."""
struct ContiguousVectorAdapter <: AbstractFieldAdapter end

abstract type FieldFace end
struct LeftFace <: FieldFace end
struct RightFace <: FieldFace end

"""Select the adapter for a field. Applications add one method for a new type."""
function field_adapter end
field_adapter(::AbstractVector) = ContiguousVectorAdapter()

validate_field(::AbstractFieldAdapter, field) = nothing

function validate_field(::ContiguousVectorAdapter, field)
    length(field) >= 3 || throw(DimensionMismatch(
        "a halo field needs two ghosts and an owned value",
    ))
    return nothing
end

"""Construct a field-shaped cotangent through the registered adapter."""
function shadow_like end
shadow_like(::ContiguousVectorAdapter, field) = similar(field)
shadow_like(field) = shadow_like(field_adapter(field), field)

"""Clear a field cotangent through the registered adapter."""
function zero_shadow! end

function zero_shadow!(::ContiguousVectorAdapter, shadow)
    fill!(shadow, zero(eltype(shadow)))
    return shadow
end

zero_shadow!(shadow) = zero_shadow!(field_adapter(shadow), shadow)

"""
    communication_shadow(adapter, primal, shadow)

Return a field usable by the transfer adjoint, aliasing the mutable cotangent
storage in `shadow`. Defaults to `shadow`. Override when an AD-generated shadow
does not preserve fixed topology/layout metadata: borrow that metadata from
`primal`, never its mutable numerical data. Do not copy the full field or reset
cotangents. This hook is not a derivative rule for active transfer coefficients.
Metadata must remain fixed through forward and reverse; current transfers
differentiate mutable packed values only.
"""
communication_shadow(::AbstractFieldAdapter, primal, shadow) = shadow

"""
    communication_storage_disjoint(adapter, primal, shadow)

Conservative opt-in check for runtime-activity-enabled communication rules.
Return true only when every numerical storage read/written by the transfer in
the primal is disjoint from its shadow. Fixed read-only metadata may be shared.
The default rejects this optional mode; ordinary static-activity rules do not
use this hook. Runtime-inactive or partially aliased transfer fields are not
supported, even when local Enzyme runtime activity is enabled.
"""
communication_storage_disjoint(::AbstractFieldAdapter, primal, shadow) = false
communication_storage_disjoint(::ContiguousVectorAdapter, primal, shadow) =
    !Base.mightalias(primal,shadow)

"""Allocate a face buffer in the field's memory backend."""
function communication_buffer end
communication_buffer(::ContiguousVectorAdapter, field, ::FieldFace) =
    similar(field, 1)

function pack_owned! end
function unpack_ghost_copy! end
function unpack_ghost_add! end
function pack_ghost_shadow! end
function unpack_owned_add! end
function clear_ghost_shadow! end

function pack_owned!(buffer, ::ContiguousVectorAdapter, field, ::LeftFace)
    buffer[1] = field[2]
    return buffer
end

function pack_owned!(buffer, ::ContiguousVectorAdapter, field, ::RightFace)
    buffer[1] = field[end - 1]
    return buffer
end

function unpack_ghost_copy!(
    ::ContiguousVectorAdapter,
    field,
    ::LeftFace,
    buffer,
)
    field[1] = buffer[1]
    return field
end

function unpack_ghost_add!(
    ::ContiguousVectorAdapter,
    field,
    ::LeftFace,
    buffer,
)
    field[1] += buffer[1]
    return field
end

function unpack_ghost_add!(
    ::ContiguousVectorAdapter,
    field,
    ::RightFace,
    buffer,
)
    field[end] += buffer[1]
    return field
end

function unpack_ghost_copy!(
    ::ContiguousVectorAdapter,
    field,
    ::RightFace,
    buffer,
)
    field[end] = buffer[1]
    return field
end

function pack_ghost_shadow!(
    buffer,
    ::ContiguousVectorAdapter,
    shadow,
    ::LeftFace,
)
    buffer[1] = shadow[1]
    return buffer
end

function pack_ghost_shadow!(
    buffer,
    ::ContiguousVectorAdapter,
    shadow,
    ::RightFace,
)
    buffer[1] = shadow[end]
    return buffer
end

function unpack_owned_add!(
    ::ContiguousVectorAdapter,
    shadow,
    ::LeftFace,
    buffer,
)
    shadow[2] += buffer[1]
    return shadow
end

function unpack_owned_add!(
    ::ContiguousVectorAdapter,
    shadow,
    ::RightFace,
    buffer,
)
    shadow[end - 1] += buffer[1]
    return shadow
end

function clear_ghost_shadow!(
    ::ContiguousVectorAdapter,
    shadow,
    ::LeftFace,
)
    shadow[1] = zero(eltype(shadow))
    return shadow
end

function clear_ghost_shadow!(
    ::ContiguousVectorAdapter,
    shadow,
    ::RightFace,
)
    shadow[end] = zero(eltype(shadow))
    return shadow
end

# ---------------------------------------------------------------------------
# Per-call activity-independent metadata
# ---------------------------------------------------------------------------

abstract type Ownership end
struct Partitioned <: Ownership end
struct Replicated <: Ownership end
struct LocalOnly <: Ownership end

abstract type ArgumentRole end
struct RequestedInput <: ArgumentRole end
struct Workspace <: ArgumentRole end
struct OperationBundle <: ArgumentRole end

"""
An Enzyme annotation plus SAIGA's independent ownership and value role.
SAIGA deliberately does not define another `Active` or `Const` hierarchy.
"""
struct DistributedArgument{O<:Ownership,R<:ArgumentRole,A}
    annotation::A
end

partitioned(value) =
    DistributedArgument{Partitioned,RequestedInput,typeof(value)}(value)
replicated(value) =
    DistributedArgument{Replicated,RequestedInput,typeof(value)}(value)
local_argument(value) =
    DistributedArgument{LocalOnly,OperationBundle,typeof(value)}(value)
workspace(value) =
    DistributedArgument{LocalOnly,Workspace,typeof(value)}(value)

annotation(argument::DistributedArgument) = argument.annotation

"""Collective Enzyme entry point, supplied by the Enzyme/MPI extension."""
function autodiff end

"""Extension point for assembling cotangents of replicated logical values."""
function reduce_replicated end
