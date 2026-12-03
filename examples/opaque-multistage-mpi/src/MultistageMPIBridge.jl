module MultistageMPIBridge

using Enzyme
using MPI
using ..HiddenMultistageApplication

export MPIHaloPlan,
       MultistagePlan,
       MultistageTape,
       value_and_gradient!,
       forward_halo!,
       reverse_halo!

const App = HiddenMultistageApplication

struct MPIHaloPlan{C,P}
    comm::C
    state_port::P
    left_rank::Int
    right_rank::Int
    tag_base::Int
end

function MPIHaloPlan(comm, state_port; tag_base=1400)
    rank = MPI.Comm_rank(comm)
    nranks = MPI.Comm_size(comm)
    return MPIHaloPlan(
        comm,
        state_port,
        mod(rank - 1, nranks),
        mod(rank + 1, nranks),
        tag_base,
    )
end

struct MultistagePlan{O,OP,H}
    operator::O
    operator_port::OP
    halo::H
    root::Int
end

function MultistagePlan(operator, state, comm; root=0)
    operator_port = App.operator_port(operator)
    App.stage_footprint(operator_port, operator, Val(1)) == (0,) ||
        throw(ArgumentError("stage 1 footprint must be (0,)"))
    for stage in (Val(2), Val(3))
        App.stage_footprint(operator_port, operator, stage) == (-1, 0, 1) ||
            throw(ArgumentError("stages 2 and 3 require footprint (-1, 0, 1)"))
    end
    App.stage_effect(operator_port, operator, Val(1)) == :overwrite_active ||
        throw(ArgumentError("stage 1 must declare overwrite_active"))
    App.stage_effect(operator_port, operator, Val(2)) == :overwrite_active ||
        throw(ArgumentError("stage 2 must declare overwrite_active"))
    state_port = App.state_port(state)
    return MultistagePlan(
        operator,
        operator_port,
        MPIHaloPlan(comm, state_port),
        root,
    )
end

struct MultistageTape{T}
    stage1_inputs::Vector{T}
    stage2_inputs::Vector{NTuple{3,T}}
    stage3_inputs::Vector{NTuple{3,T}}
    stage3_outputs::Vector{T}
end

function epoch_tags(plan::MPIHaloPlan, epoch, reverse)
    offset = reverse ? 500 : 0
    first_tag = plan.tag_base + offset + 10 * epoch
    return first_tag + 1, first_tag + 2
end

function forward_halo!(plan::MPIHaloPlan, state, epoch)
    port = plan.state_port
    send_left = zeros(typeof(App.read_owned(port, state, 1)), 1)
    send_right = similar(send_left)
    recv_left = similar(send_left)
    recv_right = similar(send_left)
    App.pack_owned_boundary!(send_left, port, state, :left)
    App.pack_owned_boundary!(send_right, port, state, :right)

    tag_to_left, tag_to_right = epoch_tags(plan, epoch, false)
    requests = MPI.Request[
        MPI.Irecv!(recv_left, plan.left_rank, tag_to_right, plan.comm),
        MPI.Irecv!(recv_right, plan.right_rank, tag_to_left, plan.comm),
        MPI.Isend(send_left, plan.left_rank, tag_to_left, plan.comm),
        MPI.Isend(send_right, plan.right_rank, tag_to_right, plan.comm),
    ]
    MPI.Waitall!(requests)
    App.unpack_ghost_copy!(port, state, :left, recv_left)
    App.unpack_ghost_copy!(port, state, :right, recv_right)
    return state
end

function reverse_halo!(plan::MPIHaloPlan, shadow, epoch)
    port = plan.state_port
    send_left = zeros(typeof(App.read_owned(port, shadow, 1)), 1)
    send_right = similar(send_left)
    recv_first = similar(send_left)
    recv_last = similar(send_left)
    App.pack_ghost_shadow!(send_left, port, shadow, :left)
    App.pack_ghost_shadow!(send_right, port, shadow, :right)

    tag_to_left, tag_to_right = epoch_tags(plan, epoch, true)
    requests = MPI.Request[
        MPI.Irecv!(recv_first, plan.left_rank, tag_to_right, plan.comm),
        MPI.Irecv!(recv_last, plan.right_rank, tag_to_left, plan.comm),
        MPI.Isend(send_left, plan.left_rank, tag_to_left, plan.comm),
        MPI.Isend(send_right, plan.right_rank, tag_to_right, plan.comm),
    ]
    MPI.Waitall!(requests)
    App.unpack_owned_add!(port, shadow, :left, recv_first)
    App.unpack_owned_add!(port, shadow, :right, recv_last)
    App.clear_halos!(port, shadow)
    return shadow
end

function local_inputs(port, state)
    count = App.owned_length(port, state)
    inputs = Vector{NTuple{3,typeof(App.read_owned(port, state, 1))}}(undef, count)
    for index in 1:count
        left = index == 1 ?
               App.read_halo(port, state, :left) :
               App.read_owned(port, state, index - 1)
        center = App.read_owned(port, state, index)
        right = index == count ?
                App.read_halo(port, state, :right) :
                App.read_owned(port, state, index + 1)
        inputs[index] = (left, center, right)
    end
    return inputs
end

function overwrite_stage1!(plan::MultistagePlan, state, inputs)
    port = plan.halo.state_port
    for index in eachindex(inputs)
        value = App.evaluate_stage1(plan.operator_port, plan.operator, inputs[index])
        App.write_owned!(port, state, index, value)
    end
    return state
end

function overwrite_stage2!(plan::MultistagePlan, state, inputs)
    port = plan.halo.state_port
    for index in eachindex(inputs)
        value = App.evaluate_stage2(plan.operator_port, plan.operator, inputs[index]...)
        App.write_owned!(port, state, index, value)
    end
    return state
end

function forward!(plan::MultistagePlan, state)
    port = plan.halo.state_port
    stage1_inputs = App.copy_owned(port, state)
    overwrite_stage1!(plan, state, stage1_inputs)

    forward_halo!(plan.halo, state, 1)
    stage2_inputs = local_inputs(port, state)
    overwrite_stage2!(plan, state, stage2_inputs)

    forward_halo!(plan.halo, state, 2)
    stage3_inputs = local_inputs(port, state)
    stage3_outputs = [
        App.evaluate_stage3(plan.operator_port, plan.operator, inputs...)
        for inputs in stage3_inputs
    ]

    local_objective = sum(abs2, stage3_outputs) / 2
    global_objective = MPI.Reduce(
        local_objective,
        MPI.SUM,
        plan.root,
        plan.halo.comm,
    )
    tape = MultistageTape(
        stage1_inputs,
        stage2_inputs,
        stage3_inputs,
        stage3_outputs,
    )
    return global_objective, tape
end

function stage1_partial(plan::MultistagePlan, value)
    derivative = only(Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.evaluate_stage1),
        Enzyme.Active,
        Enzyme.Const(plan.operator_port),
        Enzyme.Const(plan.operator),
        Enzyme.Active(value),
    ))
    _, _, dvalue = derivative
    return dvalue
end

function stage2_partials(plan::MultistagePlan, left, center, right)
    derivative = only(Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.evaluate_stage2),
        Enzyme.Active,
        Enzyme.Const(plan.operator_port),
        Enzyme.Const(plan.operator),
        Enzyme.Active(left),
        Enzyme.Active(center),
        Enzyme.Active(right),
    ))
    _, _, dleft, dcenter, dright = derivative
    return dleft, dcenter, dright
end

function stage3_partials(plan::MultistagePlan, left, center, right)
    derivative = only(Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(App.evaluate_stage3),
        Enzyme.Active,
        Enzyme.Const(plan.operator_port),
        Enzyme.Const(plan.operator),
        Enzyme.Active(left),
        Enzyme.Active(center),
        Enzyme.Active(right),
    ))
    _, _, dleft, dcenter, dright = derivative
    return dleft, dcenter, dright
end

function scatter_three!(port, shadow, index, dleft, dcenter, dright)
    count = App.owned_length(port, shadow)
    App.add_owned!(port, shadow, index, dcenter)
    if index == 1
        App.add_halo!(port, shadow, :left, dleft)
    else
        App.add_owned!(port, shadow, index - 1, dleft)
    end
    if index == count
        App.add_halo!(port, shadow, :right, dright)
    else
        App.add_owned!(port, shadow, index + 1, dright)
    end
    return shadow
end

function reverse!(plan::MultistagePlan, state, tape::MultistageTape)
    port = plan.halo.state_port
    rank = MPI.Comm_rank(plan.halo.comm)
    seed = [rank == plan.root ? one(eltype(tape.stage3_outputs)) :
            zero(eltype(tape.stage3_outputs))]
    MPI.Bcast!(seed, plan.root, plan.halo.comm)

    dstate2 = App.shadow_like(port, state)
    for index in eachindex(tape.stage3_inputs)
        partials = stage3_partials(plan, tape.stage3_inputs[index]...)
        output_seed = seed[1] * tape.stage3_outputs[index]
        scatter_three!(port, dstate2, index, (output_seed .* partials)...)
    end
    halo2_before = App.halo_values(port, dstate2)
    reverse_halo!(plan.halo, dstate2, 2)
    halo2_after = App.halo_values(port, dstate2)

    dstate1 = App.shadow_like(port, state)
    for index in eachindex(tape.stage2_inputs)
        partials = stage2_partials(plan, tape.stage2_inputs[index]...)
        output_seed = App.read_owned(port, dstate2, index)
        scatter_three!(port, dstate1, index, (output_seed .* partials)...)
    end
    halo1_before = App.halo_values(port, dstate1)
    reverse_halo!(plan.halo, dstate1, 1)
    halo1_after = App.halo_values(port, dstate1)

    gradient = similar(tape.stage1_inputs)
    for index in eachindex(gradient)
        gradient[index] = App.read_owned(port, dstate1, index) *
                          stage1_partial(plan, tape.stage1_inputs[index])
    end
    trace = (
        halo2_before=halo2_before,
        halo2_after=halo2_after,
        halo1_before=halo1_before,
        halo1_after=halo1_after,
    )
    return gradient, trace
end

function value_and_gradient!(plan::MultistagePlan, state)
    value, tape = forward!(plan, state)
    gradient, trace = reverse!(plan, state, tape)
    return value, gradient, trace, tape
end

end # module
