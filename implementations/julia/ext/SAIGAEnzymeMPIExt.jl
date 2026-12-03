module SAIGAEnzymeMPIExt

using SAIGA
using Enzyme
using MPI

const Rules = Enzyme.EnzymeRules

# Enzyme can select MixedDuplicated at an inner custom-rule boundary even
# when the caller supplied Duplicated (immutable scalar fields plus arrays).
const FieldDuplication = Union{Enzyme.Duplicated,Enzyme.DuplicatedNoNeed,Enzyme.MixedDuplicated}
field_shadow(field::Union{Enzyme.Duplicated,Enzyme.DuplicatedNoNeed}) = field.dval
field_shadow(field::Enzyme.MixedDuplicated) = field.dval[]

# Runtime activity may represent inactive storage by aliasing primal/shadow.
# This limited mode permits local wrapper activity, not dynamic transfer
# activity. Reject unsupported storage and rank-varying activity collectively
# BEFORE any field mutation or point-to-point communication.
function validate_runtime_transfer_activity(config, plan, field)
    Rules.runtime_activity(config) || return nothing
    state = if field isa Enzyme.Const
        0
    else
        try
            adapter = SAIGA.field_adapter(field.val)
            shadow = SAIGA.communication_shadow(adapter,field.val,field_shadow(field))
            SAIGA.communication_storage_disjoint(adapter,field.val,shadow) ? 1 : -1
        catch
            -1
        end
    end
    comm = SAIGA.communicator(plan)
    lo = MPI.Allreduce(state,MPI.MIN,comm)
    hi = MPI.Allreduce(state,MPI.MAX,comm)
    lo == hi && lo >= 0 || throw(ArgumentError(
        "runtime activity requires uniformly Const transfer fields or an adapter-verified " *
        "disjoint active shadow on every rank; dynamic/aliased transfer activity is unsupported"))
    return nothing
end

# Enzyme owns differentiation of local formulas. SAIGA defines rules only for
# semantic distributed operations.
function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.exchange!)},
    ::Type{<:Enzyme.Const},
    plan::Enzyme.Const,
    field::FieldDuplication,
)
    validate_runtime_transfer_activity(config,plan.val,field)
    SAIGA.exchange!(plan.val, field.val)
    return Rules.AugmentedReturn(nothing, nothing, nothing)
end

function Rules.reverse(
    ::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.exchange!)},
    ::Type{<:Enzyme.Const},
    ::Nothing,
    plan::Enzyme.Const,
    field::FieldDuplication,
)
    shadow = SAIGA.communication_shadow(
        SAIGA.field_adapter(field.val), field.val, field_shadow(field))
    SAIGA.reverse_exchange!(plan.val, shadow)
    return (nothing, nothing)
end

function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.exchange!)},
    ::Type{<:Enzyme.Const},
    plan::Enzyme.Const,
    field::Enzyme.Const,
)
    validate_runtime_transfer_activity(config,plan.val,field)
    SAIGA.exchange!(plan.val, field.val)
    return Rules.AugmentedReturn(nothing, nothing, nothing)
end

function Rules.reverse(
    ::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.exchange!)},
    ::Type{<:Enzyme.Const},
    ::Nothing,
    ::Enzyme.Const,
    ::Enzyme.Const,
)
    return (nothing, nothing)
end

function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.global_sum)},
    ::Type{<:Enzyme.Active},
    plan::Enzyme.Const,
    local_value::Enzyme.Active{T},
) where {T<:Number}
    value = SAIGA.global_sum(plan.val, local_value.val)
    primal = Rules.needs_primal(config) ? value : nothing
    return Rules.AugmentedReturn(primal, nothing, nothing)
end

function Rules.reverse(
    ::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.global_sum)},
    output_seed::Enzyme.Active,
    ::Nothing,
    plan::Enzyme.Const,
    local_value::Enzyme.Active{T},
) where {T<:Number}
    comm = SAIGA.communicator(plan.val)
    local_seed = convert(T, output_seed.val)
    global_seed = MPI.Allreduce(local_seed, MPI.SUM, comm)
    return (nothing, global_seed)
end

function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.global_sum)},
    ::Type{<:Enzyme.Const},
    plan::Enzyme.Const,
    value::Enzyme.Const{T},
) where {T<:Number}
    result = SAIGA.global_sum(plan.val, value.val)
    primal = Rules.needs_primal(config) ? result : nothing
    return Rules.AugmentedReturn(primal, nothing, nothing)
end

function Rules.reverse(
    ::Rules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(SAIGA.global_sum)},
    ::Type{<:Enzyme.Const},
    ::Nothing,
    ::Enzyme.Const,
    ::Enzyme.Const{T},
) where {T<:Number}
    return (nothing, nothing)
end

# Callable capabilities reuse the primitive rules. Their plan is captured in
# the constant callable rather than passed as a differentiated argument.
function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    op::Enzyme.Const{<:SAIGA.ExchangeOperation},
    return_activity::Type{<:Enzyme.Const},
    field::Union{Enzyme.Const,FieldDuplication},
)
    return Rules.augmented_primal(
        config, Enzyme.Const(SAIGA.exchange!), return_activity,
        Enzyme.Const(op.val.plan), field,
    )
end

function Rules.reverse(
    config::Rules.RevConfigWidth{1},
    op::Enzyme.Const{<:SAIGA.ExchangeOperation},
    return_activity::Type{<:Enzyme.Const},
    tape::Nothing,
    field::Union{Enzyme.Const,FieldDuplication},
)
    _, dfield = Rules.reverse(
        config, Enzyme.Const(SAIGA.exchange!), return_activity, tape,
        Enzyme.Const(op.val.plan), field,
    )
    return (dfield,)
end

function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    op::Enzyme.Const{<:SAIGA.AllreduceSumOperation},
    return_activity::Type{<:Enzyme.Active},
    value::Enzyme.Active{T},
) where {T<:Number}
    return Rules.augmented_primal(
        config, Enzyme.Const(SAIGA.global_sum), return_activity,
        Enzyme.Const(op.val.plan), value,
    )
end

function Rules.reverse(
    config::Rules.RevConfigWidth{1},
    op::Enzyme.Const{<:SAIGA.AllreduceSumOperation},
    seed::Enzyme.Active,
    tape::Nothing,
    value::Enzyme.Active{T},
) where {T<:Number}
    _, dvalue = Rules.reverse(
        config, Enzyme.Const(SAIGA.global_sum), seed, tape,
        Enzyme.Const(op.val.plan), value,
    )
    return (dvalue,)
end

function Rules.augmented_primal(
    config::Rules.RevConfigWidth{1},
    op::Enzyme.Const{<:SAIGA.AllreduceSumOperation},
    return_activity::Type{<:Enzyme.Const},
    value::Enzyme.Const{T},
) where {T<:Number}
    return Rules.augmented_primal(
        config, Enzyme.Const(SAIGA.global_sum), return_activity,
        Enzyme.Const(op.val.plan), value,
    )
end

function Rules.reverse(
    config::Rules.RevConfigWidth{1},
    op::Enzyme.Const{<:SAIGA.AllreduceSumOperation},
    return_activity::Type{<:Enzyme.Const},
    tape::Nothing,
    value::Enzyme.Const{T},
) where {T<:Number}
    _, dvalue = Rules.reverse(
        config, Enzyme.Const(SAIGA.global_sum), return_activity, tape,
        Enzyme.Const(op.val.plan), value,
    )
    return (dvalue,)
end

activity_code(::Enzyme.Const) = 0
activity_code(::Enzyme.Active) = 1
activity_code(::Enzyme.Duplicated) = 2
activity_code(::Enzyme.DuplicatedNoNeed) = 3
activity_code(::Type{<:Enzyme.Const}) = 0
activity_code(::Type{<:Enzyme.Active}) = 1
activity_code(::Type{<:Enzyme.Duplicated}) = 2
activity_code(::Type{<:Enzyme.DuplicatedNoNeed}) = 3

ownership_code(::SAIGA.DistributedArgument{SAIGA.Partitioned}) = 1
ownership_code(::SAIGA.DistributedArgument{SAIGA.Replicated}) = 2
ownership_code(::SAIGA.DistributedArgument{SAIGA.LocalOnly}) = 3

role_code(::SAIGA.DistributedArgument{O,SAIGA.RequestedInput}) where {O} = 1
role_code(::SAIGA.DistributedArgument{O,SAIGA.Workspace}) where {O} = 2
role_code(::SAIGA.DistributedArgument{O,SAIGA.OperationBundle}) where {O} = 3

output_semantics_code(::SAIGA.SingleReplicated) = 1

function validate_collective_signature(runtime, output, arguments, runtime_activity=false)
    semantics = SAIGA.output_semantics(output)
    signature = Int[
        length(arguments),
        activity_code(SAIGA.output_activity(output)),
        output_semantics_code(semantics),
        SAIGA.seed_rank(semantics),
        Int(runtime_activity),
    ]
    for argument in arguments
        push!(
            signature,
            ownership_code(argument),
            role_code(argument),
            activity_code(SAIGA.annotation(argument)),
        )
    end
    comm = SAIGA.communicator(runtime)
    minimum_signature = MPI.Allreduce(signature, MPI.MIN, comm)
    maximum_signature = MPI.Allreduce(signature, MPI.MAX, comm)
    minimum_signature == maximum_signature || throw(ArgumentError(
        "all ranks must use the same output semantics, argument count, role, " *
        "ownership, activity, and runtime_activity setting",
    ))
    seed = SAIGA.seed_rank(semantics)
    nranks = MPI.Comm_size(comm)
    0 <= seed < nranks || throw(ArgumentError(
        "output seed rank $seed is outside communicator size $nranks",
    ))
    return nothing
end

SAIGA.reduce_replicated(runtime::SAIGA.AbstractRuntime, value::Number) =
    MPI.Allreduce(value, MPI.SUM, SAIGA.communicator(runtime))

SAIGA.reduce_replicated(runtime::SAIGA.AbstractRuntime, value::AbstractArray) =
    MPI.Allreduce(value, MPI.SUM, SAIGA.communicator(runtime))

snapshot_shadow(::SAIGA.DistributedArgument) = nothing

function snapshot_shadow(
    argument::SAIGA.DistributedArgument{SAIGA.Replicated},
)
    value = SAIGA.annotation(argument)
    if value isa Union{Enzyme.Duplicated,Enzyme.DuplicatedNoNeed}
        return copy(value.dval)
    end
    return nothing
end

function globalize_gradient!(
    ::SAIGA.AbstractRuntime,
    ::SAIGA.DistributedArgument{O},
    gradient,
    ::Any,
) where {O<:Union{SAIGA.Partitioned,SAIGA.LocalOnly}}
    return gradient
end

function globalize_gradient!(
    runtime::SAIGA.AbstractRuntime,
    argument::SAIGA.DistributedArgument{SAIGA.Replicated},
    gradient,
    baseline,
)
    value = SAIGA.annotation(argument)
    if value isa Enzyme.Active
        return SAIGA.reduce_replicated(runtime, gradient)
    elseif value isa Union{Enzyme.Duplicated,Enzyme.DuplicatedNoNeed}
        baseline === nothing && error("missing replicated shadow snapshot")
        local_contribution = value.dval .- baseline
        global_contribution = SAIGA.reduce_replicated(runtime, local_contribution)
        value.dval .= baseline .+ global_contribution
    end
    return gradient
end

"""
Differentiate `f(args...)` with Enzyme and assemble cotangents according to the
independent SAIGA ownership annotations. The prepared runtime is orchestration
state only and is not inserted into the application argument list.

`runtime_activity=true` enables Enzyme's local runtime activity checks. This
setting must agree across ranks. It does not enable runtime-inactive/partially
aliased transfer fields: every transfer is uniformly Const or uses an adapter
that verifies disjoint numerical primal/shadow storage. The default is false.
"""
function SAIGA.autodiff(
    runtime::SAIGA.AbstractRuntime,
    f,
    output::SAIGA.DistributedOutput,
    arguments::SAIGA.DistributedArgument...;
    runtime_activity::Bool=false,
)
    validate_collective_signature(runtime, output, arguments, runtime_activity)
    baselines = map(snapshot_shadow, arguments)
    annotations = map(SAIGA.annotation, arguments)
    forward, pullback = Enzyme.autodiff_thunk(
        Enzyme.set_runtime_activity(Enzyme.ReverseSplitWithPrimal,runtime_activity),
        Enzyme.Const{typeof(f)},
        SAIGA.output_activity(output),
        map(typeof, annotations)...,
    )
    tape, primal, _ = forward(Enzyme.Const(f), annotations...)

    semantics = SAIGA.output_semantics(output)
    comm = SAIGA.communicator(runtime)
    rank = MPI.Comm_rank(comm)
    selected_seed = rank == SAIGA.seed_rank(semantics) ?
        one(primal) : zero(primal)
    gradients = pullback(
        Enzyme.Const(f),
        annotations...,
        selected_seed,
        tape,
    )[1]
    assembled = ntuple(length(arguments)) do index
        globalize_gradient!(
            runtime,
            arguments[index],
            gradients[index],
            baselines[index],
        )
    end
    return assembled, primal
end


"""
Compatibility entry point for the original v0.0 API.

An unqualified active scalar return is interpreted as one replicated logical
output seeded on rank zero. New code should pass `SAIGA.output(...)`
explicitly so return activity and distributed output semantics stay separate.
"""
function SAIGA.autodiff(
    runtime::SAIGA.AbstractRuntime,
    f,
    return_activity,
    arguments::SAIGA.DistributedArgument...,
)
    distributed_output = SAIGA.output(
        return_activity,
        SAIGA.SingleReplicated(; seed_rank=0),
    )
    return SAIGA.autodiff(runtime, f, distributed_output, arguments...)
end

end # module
