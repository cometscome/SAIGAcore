module SAIGAHaloReference

export PartitionedField,
       partition_field,
       flatten_owned,
       set_halo!,
       stencil,
       fold_halo_adjoint!,
       value_and_gradient

"""A deterministic, single-process model of an equally partitioned field."""
mutable struct PartitionedField{T}
    owned::Vector{Vector{T}}
    left_halo::Vector{T}
    right_halo::Vector{T}
end

previous_rank(rank, nranks) = mod1(rank - 1, nranks)
next_rank(rank, nranks) = mod1(rank + 1, nranks)

function partition_field(x::AbstractVector{T}, nranks::Integer) where {T}
    nranks > 0 || throw(ArgumentError("nranks must be positive"))
    length(x) % nranks == 0 ||
        throw(ArgumentError("this reference requires an equal decomposition"))

    local_size = length(x) ÷ nranks
    local_size > 0 || throw(ArgumentError("each rank must own at least one value"))

    owned = [collect(x[(rank - 1) * local_size + 1:rank * local_size])
             for rank in 1:nranks]
    return PartitionedField(owned, zeros(T, nranks), zeros(T, nranks))
end

flatten_owned(field::PartitionedField) = reduce(vcat, field.owned)

"""Populate periodic left and right halos from the values owned by neighbors."""
function set_halo!(field::PartitionedField)
    nranks = length(field.owned)
    for rank in 1:nranks
        left_owner = previous_rank(rank, nranks)
        right_owner = next_rank(rank, nranks)
        field.left_halo[rank] = field.owned[left_owner][end]
        field.right_halo[rank] = field.owned[right_owner][1]
    end
    return field
end

"""Apply `2x[i] - x[i-1] - x[i+1]` using the populated halos."""
function stencil(field::PartitionedField{T}) where {T}
    result = [zeros(T, length(local_values)) for local_values in field.owned]

    for rank in eachindex(field.owned)
        local_values = field.owned[rank]
        local_result = result[rank]
        for index in eachindex(local_values)
            left = index == firstindex(local_values) ?
                   field.left_halo[rank] : local_values[index - 1]
            right = index == lastindex(local_values) ?
                    field.right_halo[rank] : local_values[index + 1]
            local_result[index] = 2 * local_values[index] - left - right
        end
    end

    return result
end

"""Pull back the local stencil, leaving boundary contributions in halo shadows."""
function stencil_pullback(dy::Vector{Vector{T}}) where {T}
    downed = [zeros(T, length(local_values)) for local_values in dy]
    dleft_halo = zeros(T, length(dy))
    dright_halo = zeros(T, length(dy))

    for rank in eachindex(dy)
        local_dy = dy[rank]
        for index in eachindex(local_dy)
            cotangent = local_dy[index]
            downed[rank][index] += 2 * cotangent

            if index == firstindex(local_dy)
                dleft_halo[rank] -= cotangent
            else
                downed[rank][index - 1] -= cotangent
            end

            if index == lastindex(local_dy)
                dright_halo[rank] -= cotangent
            else
                downed[rank][index + 1] -= cotangent
            end
        end
    end

    return downed, dleft_halo, dright_halo
end

"""Reverse a halo copy by summing ghost cotangents into their owners."""
function fold_halo_adjoint!(
    downed::Vector{Vector{T}},
    dleft_halo::Vector{T},
    dright_halo::Vector{T},
) where {T}
    nranks = length(downed)
    length(dleft_halo) == nranks || throw(DimensionMismatch("left halo shadow"))
    length(dright_halo) == nranks || throw(DimensionMismatch("right halo shadow"))

    for rank in nranks:-1:1
        left_owner = previous_rank(rank, nranks)
        right_owner = next_rank(rank, nranks)
        downed[left_owner][end] += dleft_halo[rank]
        downed[right_owner][1] += dright_halo[rank]
    end

    fill!(dleft_halo, zero(T))
    fill!(dright_halo, zero(T))
    return downed
end

"""Evaluate the global objective and its hand-written distributed adjoint."""
function value_and_gradient(x::AbstractVector{T}, nranks::Integer) where {T}
    field = partition_field(x, nranks)
    set_halo!(field)
    y = stencil(field)

    value = sum(sum(abs2, local_y) for local_y in y) / 2
    # For J = 1/2 ||y||^2, the seed of the stencil output is y.
    downed, dleft_halo, dright_halo = stencil_pullback(y)

    trace = (
        left_halo = copy(field.left_halo),
        right_halo = copy(field.right_halo),
        left_halo_cotangent_before_fold = copy(dleft_halo),
        right_halo_cotangent_before_fold = copy(dright_halo),
    )

    fold_halo_adjoint!(downed, dleft_halo, dright_halo)
    trace = merge(trace, (
        left_halo_cotangent_after_fold = copy(dleft_halo),
        right_halo_cotangent_after_fold = copy(dright_halo),
    ))

    return value, reduce(vcat, downed), trace
end

end # module
