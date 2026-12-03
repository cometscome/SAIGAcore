module HiddenApplicationBridge

using Enzyme
using ..HiddenApplication
using ..SAIGA

import ..SAIGA: add_halo!,
                add_owned!,
                clear_halo!,
                halo_values,
                kernel_forward,
                kernel_objective,
                kernel_pullback!,
                local_length,
                owned_values,
                rank_count,
                read_halo,
                read_owned,
                write_halo!,
                zero_shadow

export HiddenFieldAdapter, OpaqueEnzymeRule

"""SAIGA adapter holding only the application's public state capability."""
struct HiddenFieldAdapter{P} <: SAIGA.AbstractStateAdapter
    port::P
end

HiddenFieldAdapter(state::HiddenApplication.SecretField) =
    HiddenFieldAdapter(HiddenApplication.state_port(state))

rank_count(adapter::HiddenFieldAdapter, state) =
    HiddenApplication.rank_count(adapter.port, state)
local_length(adapter::HiddenFieldAdapter, state, rank) =
    HiddenApplication.local_length(adapter.port, state, rank)
read_owned(adapter::HiddenFieldAdapter, state, rank, index) =
    HiddenApplication.read_owned(adapter.port, state, rank, index)
read_halo(adapter::HiddenFieldAdapter, state, rank, side) =
    HiddenApplication.read_halo(adapter.port, state, rank, side)
write_halo!(adapter::HiddenFieldAdapter, state, rank, side, value) =
    HiddenApplication.write_halo!(adapter.port, state, rank, side, value)
add_owned!(adapter::HiddenFieldAdapter, state, rank, index, value) =
    HiddenApplication.add_owned!(adapter.port, state, rank, index, value)
add_halo!(adapter::HiddenFieldAdapter, state, rank, side, value) =
    HiddenApplication.add_halo!(adapter.port, state, rank, side, value)
clear_halo!(adapter::HiddenFieldAdapter, state, rank, side) =
    HiddenApplication.clear_halo!(adapter.port, state, rank, side)
zero_shadow(adapter::HiddenFieldAdapter, state) =
    HiddenApplication.shadow_like(adapter.port, state)
owned_values(adapter::HiddenFieldAdapter, state) =
    HiddenApplication.collect_owned(adapter.port, state)
halo_values(adapter::HiddenFieldAdapter, state) =
    HiddenApplication.collect_halos(adapter.port, state)

"""
Local rule that knows the public footprint and callable, but not the formula or
the field representation. Enzyme differentiates across the module boundary.
"""
struct OpaqueEnzymeRule{O,P} <: SAIGA.AbstractKernelRule
    operator::O
    port::P

    function OpaqueEnzymeRule(operator::O) where {O}
        port = HiddenApplication.operator_port(operator)
        HiddenApplication.footprint(port, operator) == (-1, 0, 1) ||
            throw(ArgumentError("OpaqueEnzymeRule requires footprint (-1, 0, 1)"))
        return new{O,typeof(port)}(operator, port)
    end
end

"""Values plus the local primal inputs required by the reverse pass."""
struct OpaqueForwardTape{T}
    values::Vector{Vector{T}}
    local_inputs::Vector{Vector{NTuple{3,T}}}
end

function local_arguments(adapter, state, rank, index)
    local_size = SAIGA.local_length(adapter, state, rank)
    left = index == 1 ?
           SAIGA.read_halo(adapter, state, rank, :left) :
           SAIGA.read_owned(adapter, state, rank, index - 1)
    center = SAIGA.read_owned(adapter, state, rank, index)
    right = index == local_size ?
            SAIGA.read_halo(adapter, state, rank, :right) :
            SAIGA.read_owned(adapter, state, rank, index + 1)
    return left, center, right
end

function kernel_forward(rule::OpaqueEnzymeRule, adapter, state)
    output = [
        zeros(
            typeof(SAIGA.read_owned(adapter, state, rank, 1)),
            SAIGA.local_length(adapter, state, rank),
        )
        for rank in 1:SAIGA.rank_count(adapter, state)
    ]
    local_inputs = [
        Vector{NTuple{3,eltype(local_output)}}(undef, length(local_output))
        for local_output in output
    ]

    for rank in eachindex(output), index in eachindex(output[rank])
        left, center, right = local_arguments(adapter, state, rank, index)
        local_inputs[rank][index] = (left, center, right)
        output[rank][index] = HiddenApplication.evaluate_local(
            rule.port,
            rule.operator,
            left,
            center,
            right,
        )
    end
    return OpaqueForwardTape(output, local_inputs)
end

kernel_objective(::OpaqueEnzymeRule, tape::OpaqueForwardTape) =
    sum(sum(abs2, local_output) for local_output in tape.values) / 2

function local_partials(rule::OpaqueEnzymeRule, left, center, right)
    derivative = only(Enzyme.autodiff(
        Enzyme.Reverse,
        Enzyme.Const(HiddenApplication.evaluate_local),
        Enzyme.Active,
        Enzyme.Const(rule.port),
        Enzyme.Const(rule.operator),
        Enzyme.Active(left),
        Enzyme.Active(center),
        Enzyme.Active(right),
    ))
    _, _, dleft, dcenter, dright = derivative
    return dleft, dcenter, dright
end

function kernel_pullback!(rule::OpaqueEnzymeRule, adapter, shadow, tape::OpaqueForwardTape)
    for rank in eachindex(tape.values), index in eachindex(tape.values[rank])
        left, center, right = tape.local_inputs[rank][index]
        dleft, dcenter, dright = local_partials(rule, left, center, right)
        output_cotangent = tape.values[rank][index]
        local_size = length(tape.values[rank])

        SAIGA.add_owned!(
            adapter,
            shadow,
            rank,
            index,
            output_cotangent * dcenter,
        )

        if index == 1
            SAIGA.add_halo!(
                adapter,
                shadow,
                rank,
                :left,
                output_cotangent * dleft,
            )
        else
            SAIGA.add_owned!(
                adapter,
                shadow,
                rank,
                index - 1,
                output_cotangent * dleft,
            )
        end

        if index == local_size
            SAIGA.add_halo!(
                adapter,
                shadow,
                rank,
                :right,
                output_cotangent * dright,
            )
        else
            SAIGA.add_owned!(
                adapter,
                shadow,
                rank,
                index + 1,
                output_cotangent * dright,
            )
        end
    end
    return shadow
end

end # module
