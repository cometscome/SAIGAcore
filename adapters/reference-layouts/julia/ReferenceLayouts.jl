module ReferenceLayouts

using ..SAIGA
import ..SAIGA: rank_count,
                local_length,
                read_owned,
                read_halo,
                write_halo!,
                add_owned!,
                add_halo!,
                clear_halo!,
                zero_shadow,
                owned_values,
                halo_values

export ChunkedState,
       ChunkedAdapter,
       PaddedMatrixState,
       PaddedMatrixAdapter,
       chunked_state,
       padded_matrix_state

function decomposition_size(length_x, nranks)
    nranks > 0 || throw(ArgumentError("nranks must be positive"))
    length_x % nranks == 0 || throw(ArgumentError("equal decomposition required"))
    local_size = length_x ÷ nranks
    local_size > 0 || throw(ArgumentError("each rank must own at least one value"))
    return local_size
end

"""Layout A: owned chunks and halo arrays are stored separately."""
mutable struct ChunkedState{T}
    owned::Vector{Vector{T}}
    left_halo::Vector{T}
    right_halo::Vector{T}
end

struct ChunkedAdapter <: SAIGA.AbstractStateAdapter end

function chunked_state(x::AbstractVector{T}, nranks::Integer) where {T}
    local_size = decomposition_size(length(x), nranks)
    owned = [collect(x[(rank - 1) * local_size + 1:rank * local_size])
             for rank in 1:nranks]
    return ChunkedState(owned, zeros(T, nranks), zeros(T, nranks))
end

rank_count(::ChunkedAdapter, state::ChunkedState) = length(state.owned)
local_length(::ChunkedAdapter, state::ChunkedState, rank) = length(state.owned[rank])
read_owned(::ChunkedAdapter, state::ChunkedState, rank, index) = state.owned[rank][index]
read_halo(::ChunkedAdapter, state::ChunkedState, rank, side) =
    side === :left ? state.left_halo[rank] : state.right_halo[rank]

function write_halo!(::ChunkedAdapter, state::ChunkedState, rank, side, value)
    if side === :left
        state.left_halo[rank] = value
    else
        state.right_halo[rank] = value
    end
    return state
end

function add_owned!(::ChunkedAdapter, state::ChunkedState, rank, index, value)
    state.owned[rank][index] += value
    return state
end

function add_halo!(::ChunkedAdapter, state::ChunkedState, rank, side, value)
    if side === :left
        state.left_halo[rank] += value
    else
        state.right_halo[rank] += value
    end
    return state
end

function clear_halo!(adapter::ChunkedAdapter, state::ChunkedState, rank, side)
    return write_halo!(adapter, state, rank, side, zero(read_halo(adapter, state, rank, side)))
end

zero_shadow(::ChunkedAdapter, state::ChunkedState{T}) where {T} =
    ChunkedState([zeros(T, length(chunk)) for chunk in state.owned],
                 zeros(T, length(state.left_halo)),
                 zeros(T, length(state.right_halo)))

owned_values(::ChunkedAdapter, state::ChunkedState) = reduce(vcat, state.owned)
halo_values(::ChunkedAdapter, state::ChunkedState) =
    (left=copy(state.left_halo), right=copy(state.right_halo))

"""Layout B: each rank is one matrix row with halos in the edge columns."""
mutable struct PaddedMatrixState{T}
    storage::Matrix{T}
end

struct PaddedMatrixAdapter <: SAIGA.AbstractStateAdapter end

function padded_matrix_state(x::AbstractVector{T}, nranks::Integer) where {T}
    local_size = decomposition_size(length(x), nranks)
    storage = zeros(T, nranks, local_size + 2)
    for rank in 1:nranks
        first_global = (rank - 1) * local_size + 1
        storage[rank, 2:local_size + 1] .= x[first_global:first_global + local_size - 1]
    end
    return PaddedMatrixState(storage)
end

rank_count(::PaddedMatrixAdapter, state::PaddedMatrixState) = size(state.storage, 1)
local_length(::PaddedMatrixAdapter, state::PaddedMatrixState, rank) = size(state.storage, 2) - 2
read_owned(::PaddedMatrixAdapter, state::PaddedMatrixState, rank, index) =
    state.storage[rank, index + 1]
read_halo(::PaddedMatrixAdapter, state::PaddedMatrixState, rank, side) =
    side === :left ? state.storage[rank, 1] : state.storage[rank, end]

function write_halo!(::PaddedMatrixAdapter, state::PaddedMatrixState, rank, side, value)
    column = side === :left ? 1 : size(state.storage, 2)
    state.storage[rank, column] = value
    return state
end


function add_owned!(::PaddedMatrixAdapter, state::PaddedMatrixState, rank, index, value)
    state.storage[rank, index + 1] += value
    return state
end

function add_halo!(::PaddedMatrixAdapter, state::PaddedMatrixState, rank, side, value)
    column = side === :left ? 1 : size(state.storage, 2)
    state.storage[rank, column] += value
    return state
end

function clear_halo!(adapter::PaddedMatrixAdapter, state::PaddedMatrixState, rank, side)
    return write_halo!(adapter, state, rank, side, zero(read_halo(adapter, state, rank, side)))
end

zero_shadow(::PaddedMatrixAdapter, state::PaddedMatrixState{T}) where {T} =
    PaddedMatrixState(zeros(T, size(state.storage)))

function owned_values(adapter::PaddedMatrixAdapter, state::PaddedMatrixState)
    chunks = [
        [read_owned(adapter, state, rank, index)
         for index in 1:local_length(adapter, state, rank)]
        for rank in 1:rank_count(adapter, state)
    ]
    return reduce(vcat, chunks)
end

function halo_values(::PaddedMatrixAdapter, state::PaddedMatrixState)
    return (left=copy(state.storage[:, 1]), right=copy(state.storage[:, end]))
end

end # module
