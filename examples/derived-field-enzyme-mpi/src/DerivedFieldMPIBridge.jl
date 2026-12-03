module DerivedFieldMPIBridge

using Enzyme
using MPI
using ..SAIGA
using ..SAIGACartesian
using ..SAIGACartesianMPI
using ..DerivedFieldApplication

export DerivedFieldPlan,
       build_program,
       saiga_objective,
       enzyme_value_and_gradient!,
       enzyme_parameter_gradient,
       enzyme_value_and_u_parameter_gradient!,
       enzyme_constant_value,
       value_and_derivatives,
       value_and_gradient

const App = DerivedFieldApplication
const Cartesian = SAIGACartesianMPI

"""Topology and communication only; differentiable numerical parameters are inputs."""
struct DerivedFieldPlan{H}
    halo::H
    root::Int
end

function DerivedFieldPlan(comm; root::Int=0, tag_base::Int=2300)
    0 <= root < MPI.Comm_size(comm) || throw(ArgumentError("invalid root rank"))
    return DerivedFieldPlan(Cartesian.PeriodicHalo1DPlan(comm; tag_base), root)
end

function validate_footprints(parameters)
    producer = CartesianFootprint(App.producer_footprint(parameters))
    stencil = CartesianFootprint(
        map(offset -> (offset,), App.stencil_footprint(parameters))...,
    )
    producer.offsets == [(0,)] ||
        throw(ArgumentError("the producer must be pointwise"))
    stencil.offsets == [(-1,), (0,), (1,)] ||
        throw(ArgumentError("the stencil must declare footprint (-1, 0, 1)"))
    return nothing
end

zero_parameters(parameters::App.DerivedParameters) = App.DerivedParameters(
    zero(parameters.producer_scale),
    zero(parameters.stencil_scale),
)

add_parameters(a::App.DerivedParameters, b::App.DerivedParameters) =
    App.DerivedParameters(
        a.producer_scale + b.producer_scale,
        a.stencil_scale + b.stencil_scale,
    )

function globalize_parameters(plan::DerivedFieldPlan, parameters::App.DerivedParameters)
    local_values = [parameters.producer_scale, parameters.stencil_scale]
    global_values = MPI.Allreduce(local_values, MPI.SUM, plan.halo.comm)
    return App.DerivedParameters(global_values[1], global_values[2])
end

# Whole-array Enzyme rules specialized by activity.  Enzyme differentiates the
# numerical regions; the bridge only selects annotations and carries results.
function reverse_stencil_region!(v, dv, q, dq, parameters, seed, ::Val{false})
    Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.stencil_objective!),
        Enzyme.Active,
        Enzyme.Duplicated(v, dv),
        Enzyme.Duplicated(q, dq),
        Enzyme.Const(parameters),
        Enzyme.Const(seed),
    )
    return nothing
end

function reverse_stencil_region!(v, dv, q, dq, parameters, seed, ::Val{true})
    result = Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.stencil_objective!),
        Enzyme.Active,
        Enzyme.Duplicated(v, dv),
        Enzyme.Duplicated(q, dq),
        Enzyme.Active(parameters),
        Enzyme.Const(seed),
    )
    return only(result)[3]
end

function reverse_producer_region!(q, dq, u, du, parameters, ::Val{true}, ::Val{false})
    Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.make_q!),
        Enzyme.Const,
        Enzyme.Duplicated(q, dq),
        Enzyme.Duplicated(u, du),
        Enzyme.Const(parameters),
    )
    return nothing
end

function reverse_producer_region!(q, dq, u, _du, parameters, ::Val{false}, ::Val{true})
    result = Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.make_q!),
        Enzyme.Const,
        Enzyme.Duplicated(q, dq),
        Enzyme.Const(u),
        Enzyme.Active(parameters),
    )
    return only(result)[3]
end

function reverse_producer_region!(q, dq, u, du, parameters, ::Val{true}, ::Val{true})
    result = Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.make_q!),
        Enzyme.Const,
        Enzyme.Duplicated(q, dq),
        Enzyme.Duplicated(u, du),
        Enzyme.Active(parameters),
    )
    return only(result)[3]
end

current_request(context) = context.metadata[:derivative_request]::DerivativeRequest

"""
Build the logical program
`(u, parameters) -> q_owned -> q_ready -> (v, local_value) -> J`.
"""
function build_program(plan::DerivedFieldPlan, parameters::App.DerivedParameters)
    validate_footprints(parameters)

    produce_forward = function(context)
        u = primal(context, :u)
        p = primal(context, :parameters)
        q = fill(convert(eltype(u), NaN), length(u) + 2)
        App.make_q!(q, u, p)
        set_primal!(context, :q_owned, q)
        return nothing
    end
    produce_reverse = function(context, _tape)
        request = current_request(context)
        active_u = is_active(request, :u)
        active_parameters = is_active(request, :parameters)
        u = primal(context, :u)
        p = primal(context, :parameters)
        q = primal(context, :q_owned)
        dq = cotangent(context, :q_owned)
        du = active_u ? zeros(eltype(u), length(u)) : nothing
        dparameters = reverse_producer_region!(
            q,
            dq,
            u,
            du,
            p,
            Val(active_u),
            Val(active_parameters),
        )
        active_u && set_cotangent!(context, :u, du)
        if active_parameters
            previous = has_cotangent(context, :parameters) ?
                cotangent(context, :parameters) : zero_parameters(p)
            set_cotangent!(context, :parameters, add_parameters(previous, dparameters))
        end
        return nothing
    end
    producer = LocalRegion(
        :produce_q,
        [:u, :parameters],
        [:q_owned],
        produce_forward,
        produce_reverse;
        effect=:initialize_all_owned,
        ad_policy=:enzyme,
        reverse_state=:recompute,
    )

    halo_forward = function(context)
        q = primal(context, :q_owned)
        Cartesian.forward_halo!(plan.halo, q)
        set_primal!(context, :q_ready, q)
        return nothing
    end
    halo_reverse = function(context, _tape)
        dq = cotangent(context, :q_ready)
        context.metadata[:dq_ghost_before] = (left=dq[1], right=dq[end])
        Cartesian.reverse_halo!(plan.halo, dq)
        context.metadata[:dq_ghost_after] = (left=dq[1], right=dq[end])
        set_cotangent!(context, :q_owned, dq)
        return nothing
    end
    halo = TransferNode(
        :halo_q,
        [:q_owned],
        [:q_ready],
        halo_forward,
        halo_reverse;
        transfer_kind=:cartesian_halo,
        effect=:overwrite,
        aliases=[:q_ready => :q_owned],
        ad_policy=:custom,
        reverse_state=:store,
    )

    stencil_forward = function(context)
        q = primal(context, :q_ready)
        p = primal(context, :parameters)
        v = similar(primal(context, :u))
        local_value = App.stencil_objective!(v, q, p, one(eltype(v)))
        set_primal!(context, :v, v)
        set_primal!(context, :local_value, local_value)
        return nothing
    end
    stencil_reverse = function(context, _tape)
        request = current_request(context)
        active_parameters = is_active(request, :parameters)
        q = primal(context, :q_ready)
        v = primal(context, :v)
        p = primal(context, :parameters)
        seed = cotangent(context, :local_value)
        dq = zeros(eltype(q), length(q))
        dv = zeros(eltype(v), length(v))
        dparameters = reverse_stencil_region!(
            v,
            dv,
            q,
            dq,
            p,
            seed,
            Val(active_parameters),
        )
        set_cotangent!(context, :q_ready, dq)
        active_parameters && set_cotangent!(context, :parameters, dparameters)
        return nothing
    end
    stencil = LocalRegion(
        :stencil_objective,
        [:q_ready, :parameters],
        [:v, :local_value],
        stencil_forward,
        stencil_reverse;
        effect=:initialize_all_owned,
        ad_policy=:enzyme,
        reverse_state=:recompute,
    )

    reduction_forward = function(context)
        local_value = primal(context, :local_value)
        global_value = MPI.Allreduce(local_value, MPI.SUM, plan.halo.comm)
        set_primal!(context, :J, global_value)
        return nothing
    end
    reduction_reverse = function(context, _tape)
        rank = MPI.Comm_rank(plan.halo.comm)
        local_value = primal(context, :local_value)
        root_seed = rank == plan.root ? cotangent(context, :J) : zero(local_value)
        seed_buffer = [convert(typeof(local_value), root_seed)]
        MPI.Bcast!(seed_buffer, plan.root, plan.halo.comm)
        set_cotangent!(context, :local_value, seed_buffer[1])
        return nothing
    end
    reduction = ReductionNode(
        :global_sum,
        [:local_value],
        [:J],
        reduction_forward,
        reduction_reverse;
        reduction_kind=:sum,
        effect=:initialize_all_owned,
        ad_policy=:custom,
        reverse_state=:none,
    )

    # `[:u]` is only the legacy default. DerivativeRequest may select any
    # subset of the declared program inputs at execution time.
    return RegionProgram(
        [:u, :parameters],
        [producer, halo, stencil, reduction],
        :J,
        [:u],
    )
end

struct SAIGAEnzymeTape{P,C,T,R}
    program::P
    context::C
    forward_tape::T
    request::R
end

"""Primal-only distributed entry point seen by the outer Enzyme invocation."""
function saiga_objective(
    plan::DerivedFieldPlan,
    u::AbstractVector{T},
    parameters::App.DerivedParameters,
)::T where {T}
    program = build_program(plan, parameters)
    context = RegionContext(Dict{Symbol,Any}(:u => u, :parameters => parameters))
    value, _tape = forward_program!(program, context)
    return convert(T, value)
end

function activity_request(program, u, parameters)
    wrt = Symbol[]
    u isa Enzyme.Duplicated && push!(wrt, :u)
    parameters isa Enzyme.Active && push!(wrt, :parameters)
    seeds = isempty(wrt) ? Dict{Symbol,Any}() : Dict{Symbol,Any}(:J => 1)
    return DerivativeRequest(program; wrt, seeds)
end

function Enzyme.EnzymeRules.augmented_primal(
    config::Enzyme.EnzymeRules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(saiga_objective)},
    ::Type{<:Enzyme.Active},
    plan::Enzyme.Const,
    u::Union{Enzyme.Const{V},Enzyme.Duplicated{V}},
    parameters::Union{Enzyme.Const{P},Enzyme.Active{P}},
) where {T,V<:AbstractVector{T},P<:App.DerivedParameters}
    program = build_program(plan.val, parameters.val)
    request = activity_request(program, u, parameters)
    context = RegionContext(Dict{Symbol,Any}(
        :u => u.val,
        :parameters => parameters.val,
    ))
    value, forward_tape = forward_program!(program, context)
    typed_value = convert(T, value)

    if Enzyme.EnzymeRules.overwritten(config)[3]
        set_primal!(context, :u, copy(u.val))
    end

    tape = SAIGAEnzymeTape(program, context, forward_tape, request)
    if Enzyme.EnzymeRules.needs_primal(config)
        return Enzyme.EnzymeRules.AugmentedReturn{T,Nothing}(
            typed_value,
            nothing,
            tape,
        )
    else
        return Enzyme.EnzymeRules.AugmentedReturn{Nothing,Nothing}(
            nothing,
            nothing,
            tape,
        )
    end
end

# With no active numerical input Enzyme lowers the scalar return to `Const`.
# The primal still has to execute collectively on every MPI rank, but no reverse
# schedule or tape-derived cotangent is required.
function Enzyme.EnzymeRules.augmented_primal(
    config::Enzyme.EnzymeRules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(saiga_objective)},
    ::Type{<:Enzyme.Const},
    plan::Enzyme.Const,
    u::Enzyme.Const{V},
    parameters::Enzyme.Const{P},
) where {T,V<:AbstractVector{T},P<:App.DerivedParameters}
    program = build_program(plan.val, parameters.val)
    request = DerivativeRequest(
        program;
        wrt=Symbol[],
        seeds=Dict{Symbol,Any}(),
    )
    context = RegionContext(Dict{Symbol,Any}(
        :u => u.val,
        :parameters => parameters.val,
    ))
    value, forward_tape = forward_program!(program, context)
    tape = SAIGAEnzymeTape(program, context, forward_tape, request)
    if Enzyme.EnzymeRules.needs_primal(config)
        return Enzyme.EnzymeRules.AugmentedReturn{T,Nothing}(
            convert(T, value),
            nothing,
            tape,
        )
    else
        return Enzyme.EnzymeRules.AugmentedReturn{Nothing,Nothing}(
            nothing,
            nothing,
            tape,
        )
    end
end

accumulate_u!(::Enzyme.Const, _gradients) = nothing
function accumulate_u!(u::Enzyme.Duplicated, gradients)
    u.dval .+= gradients[:u]
    return nothing
end

function run_custom_reverse(dvalue, tape, plan, u)
    rank = MPI.Comm_rank(plan.val.halo.comm)
    request = tape.request
    seeded_request = DerivativeRequest(
        tape.program;
        wrt=request.wrt,
        seeds=isempty(request.wrt) ? Dict{Symbol,Any}() :
            Dict{Symbol,Any}(:J => (rank == plan.val.root ? dvalue.val : zero(dvalue.val))),
    )
    gradients, _trace = reverse_program!(
        tape.program,
        tape.context,
        tape.forward_tape,
        seeded_request,
    )
    accumulate_u!(u, gradients)
    return gradients
end

function Enzyme.EnzymeRules.reverse(
    ::Enzyme.EnzymeRules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(saiga_objective)},
    dvalue::Enzyme.Active,
    tape::SAIGAEnzymeTape,
    plan::Enzyme.Const,
    u::Union{Enzyme.Const{V},Enzyme.Duplicated{V}},
    ::Enzyme.Const{P},
) where {V<:AbstractVector,P<:App.DerivedParameters}
    run_custom_reverse(dvalue, tape, plan, u)
    return (nothing, nothing, nothing)
end

function Enzyme.EnzymeRules.reverse(
    ::Enzyme.EnzymeRules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(saiga_objective)},
    ::Type{<:Enzyme.Const},
    ::SAIGAEnzymeTape,
    ::Enzyme.Const,
    ::Enzyme.Const,
    ::Enzyme.Const,
)
    return (nothing, nothing, nothing)
end

function Enzyme.EnzymeRules.reverse(
    ::Enzyme.EnzymeRules.RevConfigWidth{1},
    ::Enzyme.Const{typeof(saiga_objective)},
    dvalue::Enzyme.Active,
    tape::SAIGAEnzymeTape,
    plan::Enzyme.Const,
    u::Union{Enzyme.Const{V},Enzyme.Duplicated{V}},
    ::Enzyme.Active{P},
) where {V<:AbstractVector,P<:App.DerivedParameters}
    gradients = run_custom_reverse(dvalue, tape, plan, u)
    dparameters = globalize_parameters(plan.val, gradients[:parameters]::P)::P
    return (nothing, nothing, dparameters)
end

"""Outer Enzyme with `u` active and parameters constant; accumulates into `du`."""
function enzyme_value_and_gradient!(du, plan, u, parameters)
    axes(du) == axes(u) || throw(DimensionMismatch("du must match u"))
    result = Enzyme.autodiff(
        Enzyme.ReverseWithPrimal,
        saiga_objective,
        Enzyme.Active,
        Enzyme.Const(plan),
        Enzyme.Duplicated(u, du),
        Enzyme.Const(parameters),
    )
    return result[2]
end

"""Outer Enzyme with `u` constant and replicated parameters active."""
function enzyme_parameter_gradient(plan, u, parameters)
    result = Enzyme.autodiff(
        Enzyme.ReverseWithPrimal,
        saiga_objective,
        Enzyme.Active,
        Enzyme.Const(plan),
        Enzyme.Const(u),
        Enzyme.Active(parameters),
    )
    return result[2], result[1][3]
end

"""Outer Enzyme with both `u` and replicated parameters active."""
function enzyme_value_and_u_parameter_gradient!(du, plan, u, parameters)
    axes(du) == axes(u) || throw(DimensionMismatch("du must match u"))
    result = Enzyme.autodiff(
        Enzyme.ReverseWithPrimal,
        saiga_objective,
        Enzyme.Active,
        Enzyme.Const(plan),
        Enzyme.Duplicated(u, du),
        Enzyme.Active(parameters),
    )
    return result[2], result[1][3]
end

"""Run the same custom primitive with both numerical inputs constant."""
function enzyme_constant_value(plan, u, parameters)
    result = Enzyme.autodiff(
        Enzyme.ReverseWithPrimal,
        saiga_objective,
        Enzyme.Active,
        Enzyme.Const(plan),
        Enzyme.Const(u),
        Enzyme.Const(parameters),
    )
    return result[2]
end

"""Direct SAIGA forward/reverse with an execution-time derivative request."""
function value_and_derivatives(plan, u, parameters; wrt=[:u])
    program = build_program(plan, parameters)
    context = RegionContext(Dict{Symbol,Any}(:u => u, :parameters => parameters))
    request = DerivativeRequest(
        program;
        wrt,
        seeds=isempty(wrt) ? Dict{Symbol,Any}() : Dict{Symbol,Any}(:J => one(eltype(u))),
    )
    global_value, gradients, program_trace = run_program!(program, context, request)
    if haskey(gradients, :parameters)
        gradients[:parameters] = globalize_parameters(plan, gradients[:parameters])
    end
    trace = (
        q=copy(primal(context, :q_ready)),
        v=copy(primal(context, :v)),
        dq_ghost_before=get(context.metadata, :dq_ghost_before, nothing),
        dq_ghost_after=get(context.metadata, :dq_ghost_after, nothing),
        program=program_trace,
    )
    return global_value, gradients, trace
end

"""Compatibility wrapper for the common `u`-only gradient."""
function value_and_gradient(plan, u, parameters)
    value, gradients, trace = value_and_derivatives(plan, u, parameters; wrt=[:u])
    return value, gradients[:u], trace
end

end # module
