module HiddenMultistageApplication

export SecretField,
       SecretEvolution,
       make_local_field,
       state_port,
       operator_port,
       stage_footprint,
       stage_effect,
       evaluate_stage1,
       evaluate_stage2,
       evaluate_stage3

# This application module intentionally imports neither SAIGA, MPI, nor Enzyme.

mutable struct _SecretLocalStorage{T}
    owned::Vector{T}
    left_halo::T
    right_halo::T
end

"""One MPI rank's application-owned state; its representation is private."""
mutable struct SecretField{T}
    _storage::_SecretLocalStorage{T}
end

"""Parameters of a three-stage nonlinear operation with two halo epochs."""
struct SecretEvolution{T}
    stage1_scale::T
    diffusion_scale::T
    stage3_scale::T
end

struct StatePort end
struct OperatorPort end

state_port(::SecretField) = StatePort()
operator_port(::SecretEvolution) = OperatorPort()

make_local_field(values::AbstractVector{T}) where {T} =
    SecretField(_SecretLocalStorage(collect(values), zero(T), zero(T)))

owned_length(::StatePort, state::SecretField) = length(state._storage.owned)
read_owned(::StatePort, state::SecretField, index) = state._storage.owned[index]
read_halo(::StatePort, state::SecretField, side) =
    side === :left ? state._storage.left_halo : state._storage.right_halo

function write_owned!(::StatePort, state::SecretField, index, value)
    state._storage.owned[index] = value
    return state
end

function write_halo!(::StatePort, state::SecretField, side, value)
    if side === :left
        state._storage.left_halo = value
    else
        state._storage.right_halo = value
    end
    return state
end

function add_owned!(::StatePort, state::SecretField, index, value)
    state._storage.owned[index] += value
    return state
end

function add_halo!(::StatePort, state::SecretField, side, value)
    if side === :left
        state._storage.left_halo += value
    else
        state._storage.right_halo += value
    end
    return state
end

function clear_halos!(::StatePort, state::SecretField{T}) where {T}
    state._storage.left_halo = zero(T)
    state._storage.right_halo = zero(T)
    return state
end

function shadow_like(::StatePort, state::SecretField{T}) where {T}
    return make_local_field(zeros(T, length(state._storage.owned)))
end

copy_owned(::StatePort, state::SecretField) = copy(state._storage.owned)
halo_values(::StatePort, state::SecretField) =
    (left=state._storage.left_halo, right=state._storage.right_halo)

function pack_owned_boundary!(buffer, ::StatePort, state::SecretField, side)
    index = side === :left ? firstindex(state._storage.owned) : lastindex(state._storage.owned)
    buffer[1] = state._storage.owned[index]
    return buffer
end

function unpack_ghost_copy!(port::StatePort, state::SecretField, side, buffer)
    return write_halo!(port, state, side, buffer[1])
end

function pack_ghost_shadow!(buffer, port::StatePort, state::SecretField, side)
    buffer[1] = read_halo(port, state, side)
    return buffer
end

function unpack_owned_add!(port::StatePort, state::SecretField, side, buffer)
    index = side === :left ? 1 : owned_length(port, state)
    return add_owned!(port, state, index, buffer[1])
end

# Formula opacity does not include dependency opacity. These declarations are
# visible so SAIGA can place communication and reverse it.
stage_footprint(::OperatorPort, ::SecretEvolution, ::Val{1}) = (0,)
stage_footprint(::OperatorPort, ::SecretEvolution, ::Val{2}) = (-1, 0, 1)
stage_footprint(::OperatorPort, ::SecretEvolution, ::Val{3}) = (-1, 0, 1)
stage_effect(::OperatorPort, ::SecretEvolution, ::Val{1}) = :overwrite_active
stage_effect(::OperatorPort, ::SecretEvolution, ::Val{2}) = :overwrite_active
stage_effect(::OperatorPort, ::SecretEvolution, ::Val{3}) = :read_only

_private_stage1(op::SecretEvolution, value) =
    value + op.stage1_scale * sin(value) + 0.05 * value^2

_private_stage2(op::SecretEvolution, left, center, right) =
    center^2 +
    op.diffusion_scale * (left - 2 * center + right) +
    0.1 * sin(left * right)

_private_stage3(op::SecretEvolution, left, center, right) =
    tanh(center) + op.stage3_scale * left * right + 0.2 * center * right

evaluate_stage1(::OperatorPort, op::SecretEvolution, value) =
    _private_stage1(op, value)
evaluate_stage2(::OperatorPort, op::SecretEvolution, left, center, right) =
    _private_stage2(op, left, center, right)
evaluate_stage3(::OperatorPort, op::SecretEvolution, left, center, right) =
    _private_stage3(op, left, center, right)

end # module
