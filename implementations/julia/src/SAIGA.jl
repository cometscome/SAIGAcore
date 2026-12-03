module SAIGA

export RegionContract,
       AbstractRegionNode,
       LocalRegion,
       TransferNode,
       ReductionNode,
       RegionProgram,
       DerivativeRequest,
       RegionContext,
       ProgramForwardTape,
       ProgramExecutionTrace,
       primal,
       set_primal!,
       cotangent,
       set_cotangent!,
       has_primal,
       has_cotangent,
       is_active,
       node_contract,
       node_kind,
       describe_program,
       forward_program!,
       reverse_program!,
       run_program!

# Legacy single-process oracle API. These names remain available as
# `SAIGA.<name>` for old conformance fixtures, but are intentionally not
# exported by the public package.

"""A primal value whose cotangent is requested by the legacy oracle."""
struct Active{T}
    value::T
end

"""A constant value in the legacy oracle."""
struct Const{T}
    value::T
end

"""Temporary storage whose lifetime is bounded by a differentiable plan."""
struct Scratch{T}
    value::T
end

"""Application-owned mapping between a data structure and SAIGA state operations."""
abstract type AbstractStateAdapter end

"""A communication operation together with its reverse mapping."""
abstract type AbstractCommunicationPlan end

"""A local numerical operation and the rule used to pull it back."""
abstract type AbstractKernelRule end

"""Periodic nearest-neighbor exchange; independent of the state layout."""
struct PeriodicHaloExchange <: AbstractCommunicationPlan end

"""Composition of activity, state layout, communication, and local kernel rule."""
struct SAIGAPlan{K,A,C,S}
    kernel::K
    adapter::A
    communication::C
    active::Active{S}
end

function saiga_plan(
    kernel::AbstractKernelRule,
    active::Active;
    adapter::AbstractStateAdapter,
    communication::AbstractCommunicationPlan=PeriodicHaloExchange(),
)
    return SAIGAPlan(kernel, adapter, communication, active)
end

# State-adapter interface. Concrete applications implement these operations.
function rank_count end
function local_length end
function read_owned end
function read_halo end
function write_halo! end
function add_owned! end
function add_halo! end
function clear_halo! end
function zero_shadow end
function owned_values end
function halo_values end

# Kernel-rule interface. Enzyme-backed rules can implement the same boundary.
function kernel_forward end
function kernel_objective end
function kernel_pullback! end

previous_rank(rank, nranks) = mod1(rank - 1, nranks)
next_rank(rank, nranks) = mod1(rank + 1, nranks)

"""Apply the layout-independent mathematical map `ghost = C * owned`."""
function forward_exchange!(
    ::PeriodicHaloExchange,
    adapter::AbstractStateAdapter,
    state,
)
    nranks = rank_count(adapter, state)
    for rank in 1:nranks
        left_owner = previous_rank(rank, nranks)
        right_owner = next_rank(rank, nranks)

        write_halo!(
            adapter,
            state,
            rank,
            :left,
            read_owned(adapter, state, left_owner, local_length(adapter, state, left_owner)),
        )
        write_halo!(
            adapter,
            state,
            rank,
            :right,
            read_owned(adapter, state, right_owner, 1),
        )
    end
    return state
end

"""Apply `d_owned += C' * d_ghost` and consume the ghost cotangents."""
function reverse_exchange!(
    ::PeriodicHaloExchange,
    adapter::AbstractStateAdapter,
    shadow,
)
    nranks = rank_count(adapter, shadow)

    # Reverse iteration documents the reverse epoch order. The additions commute
    # in this small example, but a real communication plan may depend on it.
    for rank in nranks:-1:1
        left_owner = previous_rank(rank, nranks)
        right_owner = next_rank(rank, nranks)

        add_owned!(
            adapter,
            shadow,
            left_owner,
            local_length(adapter, shadow, left_owner),
            read_halo(adapter, shadow, rank, :left),
        )
        add_owned!(
            adapter,
            shadow,
            right_owner,
            1,
            read_halo(adapter, shadow, rank, :right),
        )
    end

    for rank in 1:nranks
        clear_halo!(adapter, shadow, rank, :left)
        clear_halo!(adapter, shadow, rank, :right)
    end
    return shadow
end

"""Run a complete primal/reverse plan and return gradients on owned values."""
function value_and_gradient!(plan::SAIGAPlan)
    state = plan.active.value
    adapter = plan.adapter

    forward_exchange!(plan.communication, adapter, state)
    output = kernel_forward(plan.kernel, adapter, state)
    value = kernel_objective(plan.kernel, output)

    shadow = zero_shadow(adapter, state)
    kernel_pullback!(plan.kernel, adapter, shadow, output)

    trace = (
        primal_halos = halo_values(adapter, state),
        halo_cotangents_before_reverse = halo_values(adapter, shadow),
    )

    reverse_exchange!(plan.communication, adapter, shadow)
    trace = merge(trace, (
        halo_cotangents_after_reverse = halo_values(adapter, shadow),
    ))

    return value, owned_values(adapter, shadow), trace
end

# ---------------------------------------------------------------------------
# Region-program API
# ---------------------------------------------------------------------------

const _REGION_EFFECTS = Set((
    :read_only,
    :initialize_all_owned,
    :overwrite,
    :accumulate,
    :read_modify_write,
))
const _AD_POLICIES = Set((:enzyme, :custom, :none))
const _REVERSE_STATE_POLICIES = Set((
    :store,
    :recompute,
    :enzyme_tape,
    :checkpoint,
    :custom,
    :none,
))

_symbol_vector(name::Symbol) = Symbol[name]
_symbol_vector(names) = Symbol[Symbol(name) for name in names]

"""
Declarative contract for one node in a SAIGA region program.

The contract contains only orchestration facts.  Numerical implementation details
remain inside the callbacks supplied by a profile/AD bridge.
"""
struct RegionContract
    name::Symbol
    reads::Vector{Symbol}
    writes::Vector{Symbol}
    effect::Symbol
    aliases::Vector{Pair{Symbol,Symbol}}
    replayable::Bool
    ad_policy::Symbol
    reverse_state::Symbol
end

function RegionContract(
    name::Symbol,
    reads,
    writes;
    effect::Symbol=:initialize_all_owned,
    aliases=Pair{Symbol,Symbol}[],
    replayable::Bool=true,
    ad_policy::Symbol=:enzyme,
    reverse_state::Symbol=:recompute,
)
    effect in _REGION_EFFECTS ||
        throw(ArgumentError("unsupported region effect: $effect"))
    ad_policy in _AD_POLICIES ||
        throw(ArgumentError("unsupported AD policy: $ad_policy"))
    reverse_state in _REVERSE_STATE_POLICIES ||
        throw(ArgumentError("unsupported reverse-state policy: $reverse_state"))

    read_names = _symbol_vector(reads)
    write_names = _symbol_vector(writes)
    isempty(write_names) && throw(ArgumentError("region $name must declare a write"))
    length(unique(read_names)) == length(read_names) ||
        throw(ArgumentError("region $name contains duplicate reads"))
    length(unique(write_names)) == length(write_names) ||
        throw(ArgumentError("region $name contains duplicate writes"))

    alias_pairs = Pair{Symbol,Symbol}[
        Symbol(first(alias)) => Symbol(last(alias)) for alias in aliases
    ]
    for (output, input) in alias_pairs
        output in write_names ||
            throw(ArgumentError("alias output $output is not written by region $name"))
        input in read_names ||
            throw(ArgumentError("alias input $input is not read by region $name"))
    end

    return RegionContract(
        name,
        read_names,
        write_names,
        effect,
        alias_pairs,
        replayable,
        ad_policy,
        reverse_state,
    )
end

"""A scheduled unit in a region program."""
abstract type AbstractRegionNode end

"""A local numerical region; the callback may internally use Enzyme."""
struct LocalRegion{F,R} <: AbstractRegionNode
    contract::RegionContract
    forward_callback::F
    reverse_callback::R
end

function LocalRegion(
    name::Symbol,
    reads,
    writes,
    forward_callback,
    reverse_callback;
    kwargs...,
)
    contract = RegionContract(name, reads, writes; kwargs...)
    return LocalRegion(contract, forward_callback, reverse_callback)
end

"""A data-transfer region, such as a halo exchange or redistribution."""
struct TransferNode{F,R} <: AbstractRegionNode
    contract::RegionContract
    transfer_kind::Symbol
    forward_callback::F
    reverse_callback::R
end

function TransferNode(
    name::Symbol,
    reads,
    writes,
    forward_callback,
    reverse_callback;
    transfer_kind::Symbol=:custom,
    kwargs...,
)
    contract = RegionContract(name, reads, writes; kwargs...)
    return TransferNode(contract, transfer_kind, forward_callback, reverse_callback)
end

"""A collective/reduction region with an explicit reverse collective."""
struct ReductionNode{F,R} <: AbstractRegionNode
    contract::RegionContract
    reduction_kind::Symbol
    forward_callback::F
    reverse_callback::R
end

function ReductionNode(
    name::Symbol,
    reads,
    writes,
    forward_callback,
    reverse_callback;
    reduction_kind::Symbol=:sum,
    kwargs...,
)
    contract = RegionContract(name, reads, writes; kwargs...)
    return ReductionNode(contract, reduction_kind, forward_callback, reverse_callback)
end

node_contract(node::AbstractRegionNode) = node.contract
node_kind(::LocalRegion) = :local
node_kind(::TransferNode) = :transfer
node_kind(::ReductionNode) = :reduction

"""
Mutable execution state for a region program.

Logical values have distinct names even when a profile implements them with
aliased physical storage.  This makes mutation/version boundaries visible to the
scheduler without prescribing the user's array or tensor type.
"""
mutable struct RegionContext
    primals::Dict{Symbol,Any}
    cotangents::Dict{Symbol,Any}
    metadata::Dict{Symbol,Any}
end

function RegionContext(
    primals::AbstractDict{Symbol};
    cotangents::AbstractDict{Symbol}=Dict{Symbol,Any}(),
    metadata::AbstractDict{Symbol}=Dict{Symbol,Any}(),
)
    return RegionContext(
        Dict{Symbol,Any}(primals),
        Dict{Symbol,Any}(cotangents),
        Dict{Symbol,Any}(metadata),
    )
end

has_primal(context::RegionContext, name::Symbol) = haskey(context.primals, name)
has_cotangent(context::RegionContext, name::Symbol) = haskey(context.cotangents, name)

function primal(context::RegionContext, name::Symbol)
    has_primal(context, name) || throw(ArgumentError("missing primal value: $name"))
    return context.primals[name]
end

function cotangent(context::RegionContext, name::Symbol)
    has_cotangent(context, name) ||
        throw(ArgumentError("missing cotangent value: $name"))
    return context.cotangents[name]
end

function set_primal!(context::RegionContext, name::Symbol, value)
    context.primals[name] = value
    return value
end

function set_cotangent!(context::RegionContext, name::Symbol, value)
    context.cotangents[name] = value
    return value
end

"""A validated, logical single-assignment program of local and distributed regions."""
struct RegionProgram
    inputs::Vector{Symbol}
    nodes::Vector{AbstractRegionNode}
    objective::Symbol
    wrt::Vector{Symbol}
end

"""
An execution-time differentiation request.

`RegionProgram` describes what can be computed; this request selects which
program inputs receive cotangents and supplies cotangent seeds for outputs.
"""
struct DerivativeRequest
    wrt::Vector{Symbol}
    seeds::Dict{Symbol,Any}
end

function DerivativeRequest(
    program::RegionProgram;
    wrt=program.wrt,
    seeds=Dict{Symbol,Any}(program.objective => 1),
)
    wrt_names = _symbol_vector(wrt)
    length(unique(wrt_names)) == length(wrt_names) ||
        throw(ArgumentError("derivative request contains duplicate targets"))
    all(name -> name in program.inputs, wrt_names) ||
        throw(ArgumentError("derivative targets must be program inputs"))

    seed_values = Dict{Symbol,Any}(Symbol(name) => value for (name, value) in seeds)
    all(name -> name == program.objective, keys(seed_values)) || throw(ArgumentError(
        "this vertical slice accepts seeds only for objective $(program.objective)",
    ))
    isempty(wrt_names) || haskey(seed_values, program.objective) || throw(ArgumentError(
        "an active derivative request needs an objective seed",
    ))
    return DerivativeRequest(wrt_names, seed_values)
end

is_active(request::DerivativeRequest, name::Symbol) = name in request.wrt

function RegionProgram(inputs, nodes, objective::Symbol, wrt)
    input_names = _symbol_vector(inputs)
    wrt_names = _symbol_vector(wrt)
    region_nodes = AbstractRegionNode[node for node in nodes]

    length(unique(input_names)) == length(input_names) ||
        throw(ArgumentError("program contains duplicate inputs"))
    isempty(region_nodes) && throw(ArgumentError("program must contain at least one node"))

    available = Set(input_names)
    node_names = Set{Symbol}()
    for node in region_nodes
        contract = node_contract(node)
        contract.name in node_names &&
            throw(ArgumentError("duplicate region name: $(contract.name)"))
        push!(node_names, contract.name)

        missing = Symbol[name for name in contract.reads if !(name in available)]
        isempty(missing) || throw(ArgumentError(
            "region $(contract.name) reads unavailable logical values: $missing",
        ))
        overwritten = Symbol[name for name in contract.writes if name in available]
        isempty(overwritten) || throw(ArgumentError(
            "region $(contract.name) must create new logical versions, but writes: $overwritten",
        ))
        union!(available, contract.writes)
    end

    objective in available || throw(ArgumentError("objective $objective is not produced"))
    all(name -> name in input_names, wrt_names) ||
        throw(ArgumentError("all differentiation targets must be program inputs"))
    return RegionProgram(input_names, region_nodes, objective, wrt_names)
end

struct ProgramExecutionTrace
    forward_order::Vector{Symbol}
    reverse_order::Vector{Symbol}
    node_kinds::Vector{Symbol}
    metadata::Dict{Symbol,Any}
end

"""Opaque per-node state retained between a program's forward and reverse passes."""
struct ProgramForwardTape
    node_tapes::Vector{Any}
    forward_order::Vector{Symbol}
    node_kinds::Vector{Symbol}
end

"""Return a callback-free description suitable for diagnostics and documentation."""
function describe_program(program::RegionProgram)
    return (
        inputs=copy(program.inputs),
        objective=program.objective,
        wrt=copy(program.wrt),
        nodes=[(
            name=node_contract(node).name,
            kind=node_kind(node),
            reads=copy(node_contract(node).reads),
            writes=copy(node_contract(node).writes),
            effect=node_contract(node).effect,
            aliases=copy(node_contract(node).aliases),
            ad_policy=node_contract(node).ad_policy,
            reverse_state=node_contract(node).reverse_state,
        ) for node in program.nodes],
    )
end

"""Execute only the primal schedule and retain the state required by reverse mode."""
function forward_program!(program::RegionProgram, context::RegionContext)
    missing_inputs = Symbol[name for name in program.inputs if !has_primal(context, name)]
    isempty(missing_inputs) ||
        throw(ArgumentError("execution context is missing program inputs: $missing_inputs"))

    tapes = Any[]
    forward_order = Symbol[]
    node_kinds = Symbol[]
    for node in program.nodes
        tape = node.forward_callback(context)
        push!(tapes, tape)
        push!(forward_order, node_contract(node).name)
        push!(node_kinds, node_kind(node))
    end

    value = primal(context, program.objective)
    tape = ProgramForwardTape(tapes, forward_order, node_kinds)
    return value, tape
end

"""Execute the transposed schedule and accumulate cotangents into program inputs."""
function reverse_program!(
    program::RegionProgram,
    context::RegionContext,
    tape::ProgramForwardTape;
    seed=1,
)
    request = DerivativeRequest(
        program;
        seeds=Dict{Symbol,Any}(program.objective => seed),
    )
    return reverse_program!(program, context, tape, request)
end

function reverse_program!(
    program::RegionProgram,
    context::RegionContext,
    tape::ProgramForwardTape,
    request::DerivativeRequest,
)
    length(tape.node_tapes) == length(program.nodes) ||
        throw(ArgumentError("forward tape does not match the program"))
    context.metadata[:derivative_request] = request
    for (name, seed_value) in request.seeds
        set_cotangent!(context, name, seed_value)
    end

    reverse_order = Symbol[]
    if !isempty(request.wrt)
        for index in reverse(eachindex(program.nodes))
            node = program.nodes[index]
            node.reverse_callback(context, tape.node_tapes[index])
            push!(reverse_order, node_contract(node).name)
        end
    end

    gradients = Dict{Symbol,Any}()
    for name in request.wrt
        gradients[name] = cotangent(context, name)
    end
    trace = ProgramExecutionTrace(
        copy(tape.forward_order),
        reverse_order,
        copy(tape.node_kinds),
        copy(context.metadata),
    )
    return gradients, trace
end

"""
Execute a region program and its reverse schedule.

Forward/reverse callbacks are supplied by SAIGA profiles and AD bridges.  The
core only validates logical versions, orders effects, carries tapes, and seeds
the scalar objective.
"""
function run_program!(program::RegionProgram, context::RegionContext; seed=1)
    value, tape = forward_program!(program, context)
    gradients, trace = reverse_program!(program, context, tape; seed)
    return value, gradients, trace
end

function run_program!(
    program::RegionProgram,
    context::RegionContext,
    request::DerivativeRequest,
)
    value, tape = forward_program!(program, context)
    gradients, trace = reverse_program!(program, context, tape, request)
    return value, gradients, trace
end

# Public direct-Enzyme path.  It is dependency-free here; MPI and Enzyme
# implementations are supplied by package extensions.
include("DistributedCore.jl")
include("CartesianHalo.jl")

end # module
