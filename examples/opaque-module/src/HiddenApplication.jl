module HiddenApplication

export SecretField,
       SecretStencil,
       make_field,
       state_port,
       operator_port,
       footprint,
       evaluate_local

# Neither SAIGA nor Enzyme is imported here. This module owns both the storage
# representation and the local numerical formula.

struct _SecretStorage{T}
    chunks::Vector{Vector{T}}
    left_cache::Vector{T}
    right_cache::Vector{T}
end

"""Application-defined distributed field with deliberately hidden storage."""
mutable struct SecretField{T}
    _storage::_SecretStorage{T}
end

"""Application-defined operator. Its numerical formula is private."""
struct SecretStencil{T}
    coefficient::T
    right_scale::T
end

"""Capability exposing state operations without exposing storage fields."""
struct StatePort end

"""Capability exposing an operator footprint and callable, but not its formula."""
struct OperatorPort end

state_port(::SecretField) = StatePort()
operator_port(::SecretStencil) = OperatorPort()

function make_field(values::AbstractVector{T}, nranks::Integer) where {T}
    nranks > 0 || throw(ArgumentError("nranks must be positive"))
    length(values) % nranks == 0 ||
        throw(ArgumentError("equal decomposition required"))
    local_size = length(values) ÷ nranks
    local_size > 0 || throw(ArgumentError("each rank must own at least one value"))
    chunks = [
        collect(values[(rank - 1) * local_size + 1:rank * local_size])
        for rank in 1:nranks
    ]
    storage = _SecretStorage(chunks, zeros(T, nranks), zeros(T, nranks))
    return SecretField(storage)
end

rank_count(::StatePort, state::SecretField) = length(state._storage.chunks)
local_length(::StatePort, state::SecretField, rank) =
    length(state._storage.chunks[rank])
read_owned(::StatePort, state::SecretField, rank, index) =
    state._storage.chunks[rank][index]
read_halo(::StatePort, state::SecretField, rank, side) =
    side === :left ? state._storage.left_cache[rank] : state._storage.right_cache[rank]

function write_halo!(::StatePort, state::SecretField, rank, side, value)
    if side === :left
        state._storage.left_cache[rank] = value
    else
        state._storage.right_cache[rank] = value
    end
    return state
end

function add_owned!(::StatePort, state::SecretField, rank, index, value)
    state._storage.chunks[rank][index] += value
    return state
end

function add_halo!(::StatePort, state::SecretField, rank, side, value)
    if side === :left
        state._storage.left_cache[rank] += value
    else
        state._storage.right_cache[rank] += value
    end
    return state
end

function clear_halo!(port::StatePort, state::SecretField, rank, side)
    value = read_halo(port, state, rank, side)
    return write_halo!(port, state, rank, side, zero(value))
end

function shadow_like(::StatePort, state::SecretField{T}) where {T}
    chunks = [zeros(T, length(chunk)) for chunk in state._storage.chunks]
    storage = _SecretStorage(
        chunks,
        zeros(T, length(state._storage.left_cache)),
        zeros(T, length(state._storage.right_cache)),
    )
    return SecretField(storage)
end

collect_owned(::StatePort, state::SecretField) =
    reduce(vcat, copy.(state._storage.chunks))
collect_halos(::StatePort, state::SecretField) = (
    left=copy(state._storage.left_cache),
    right=copy(state._storage.right_cache),
)

"""
The visible structural contract. SAIGA may know which offsets are read because
it needs that information to construct a halo plan.
"""
footprint(::OperatorPort, ::SecretStencil) = (-1, 0, 1)

# This formula is intentionally private. A real application could place it in
# another package or a precompiled library.
function _hidden_local_formula(operator::SecretStencil, left, center, right)
    return sin(center * left) +
           exp(operator.right_scale * right) +
           operator.coefficient * center^3 +
           0.1 * left * right
end

"""Public callable capability; its implementation remains application-owned."""
evaluate_local(::OperatorPort, operator::SecretStencil, left, center, right) =
    _hidden_local_formula(operator, left, center, right)

end # module
