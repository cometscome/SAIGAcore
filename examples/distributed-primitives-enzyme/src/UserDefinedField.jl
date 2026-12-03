module UserDefinedField

export MiniField,
       owned_view,
       make_work!,
       local_objective

"""
A deliberately small application-owned field type.

The storage layout is `[left ghost, owned values..., right ghost]`, but the
type does not subtype `AbstractArray`.  SAIGA therefore cannot infer its layout
from Julia's array interface.
"""
struct MiniField{A}
    storage::A
    nowned::Int

    function MiniField(storage::A, nowned::Int) where {A}
        nowned >= 1 || throw(ArgumentError("MiniField needs an owned value"))
        length(storage) == nowned + 2 || throw(DimensionMismatch(
            "MiniField storage must contain two ghost slots",
        ))
        return new{A}(storage, nowned)
    end
end

owned_view(field::MiniField) = @view field.storage[2:field.nowned + 1]

"""
Ordinary local application code.  The complete owned part of `work` is
overwritten; no SAIGA, MPI, Enzyme, or hand-written derivative appears here.
"""
function make_work!(work::MiniField, input::MiniField, alpha)
    work.nowned == input.nowned || throw(DimensionMismatch(
        "work and input must have the same owned size",
    ))

    @inbounds for local_index in 1:input.nowned
        value = input.storage[local_index + 1]
        work.storage[local_index + 1] = sin(alpha * value) + 0.5 * value^2
    end
    return work
end

"""Local stencil objective, evaluated after SAIGA has populated the ghosts."""
function local_objective(work::MiniField)
    value = zero(eltype(work.storage))
    @inbounds for local_index in 1:work.nowned
        left = work.storage[local_index]
        center = work.storage[local_index + 1]
        right = work.storage[local_index + 2]
        stencil = center + 0.25 * (left + right)
        value += stencil^2 / 2
    end
    return value
end

end # module
