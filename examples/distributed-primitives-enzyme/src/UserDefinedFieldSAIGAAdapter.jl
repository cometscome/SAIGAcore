module UserDefinedFieldSAIGAAdapter

import SAIGA
import ..UserDefinedField: MiniField

"""
The only type-specific SAIGA object. It describes storage and cotangent
movement, not the formulas in `make_work!` or `local_objective`.
"""
struct MiniFieldAdapter <: SAIGA.AbstractFieldAdapter end

# One dispatch method connects the application-owned type to its adapter.
SAIGA.field_adapter(::MiniField) = MiniFieldAdapter()

function SAIGA.validate_field(::MiniFieldAdapter, field::MiniField)
    length(field.storage) == field.nowned + 2 || throw(DimensionMismatch(
        "MiniField adapter expects one ghost on each side",
    ))
    return nothing
end

# Cotangent construction and initialization.
function SAIGA.shadow_like(::MiniFieldAdapter, field::MiniField)
    return MiniField(similar(field.storage), field.nowned)
end

function SAIGA.zero_shadow!(::MiniFieldAdapter, shadow::MiniField)
    fill!(shadow.storage, zero(eltype(shadow.storage)))
    return shadow
end

# A GPU adapter could return a device buffer here. No MPI call belongs in the
# application adapter.
function SAIGA.communication_buffer(
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.FieldFace,
)
    return similar(field.storage, 1)
end

# Forward transfer capability: owned boundary -> send buffer -> ghost copy.
function SAIGA.pack_owned!(
    buffer,
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.LeftFace,
)
    buffer[1] = field.storage[2]
    return buffer
end

function SAIGA.pack_owned!(
    buffer,
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.RightFace,
)
    buffer[1] = field.storage[field.nowned + 1]
    return buffer
end

function SAIGA.unpack_ghost_copy!(
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.LeftFace,
    buffer,
)
    field.storage[1] = buffer[1]
    return field
end

function SAIGA.unpack_ghost_add!(
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.LeftFace,
    buffer,
)
    field.storage[1] += buffer[1]
    return field
end

function SAIGA.unpack_ghost_add!(
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.RightFace,
    buffer,
)
    field.storage[field.nowned + 2] += buffer[1]
    return field
end

function SAIGA.unpack_ghost_copy!(
    ::MiniFieldAdapter,
    field::MiniField,
    ::SAIGA.RightFace,
    buffer,
)
    field.storage[field.nowned + 2] = buffer[1]
    return field
end

# Reverse transfer capability: ghost cotangent -> send buffer -> owner add.
function SAIGA.pack_ghost_shadow!(
    buffer,
    ::MiniFieldAdapter,
    shadow::MiniField,
    ::SAIGA.LeftFace,
)
    buffer[1] = shadow.storage[1]
    return buffer
end

function SAIGA.pack_ghost_shadow!(
    buffer,
    ::MiniFieldAdapter,
    shadow::MiniField,
    ::SAIGA.RightFace,
)
    buffer[1] = shadow.storage[shadow.nowned + 2]
    return buffer
end

function SAIGA.unpack_owned_add!(
    ::MiniFieldAdapter,
    shadow::MiniField,
    ::SAIGA.LeftFace,
    buffer,
)
    shadow.storage[2] += buffer[1]
    return shadow
end

function SAIGA.unpack_owned_add!(
    ::MiniFieldAdapter,
    shadow::MiniField,
    ::SAIGA.RightFace,
    buffer,
)
    shadow.storage[shadow.nowned + 1] += buffer[1]
    return shadow
end

function SAIGA.clear_ghost_shadow!(
    ::MiniFieldAdapter,
    shadow::MiniField,
    ::SAIGA.LeftFace,
)
    shadow.storage[1] = zero(eltype(shadow.storage))
    return shadow
end

function SAIGA.clear_ghost_shadow!(
    ::MiniFieldAdapter,
    shadow::MiniField,
    ::SAIGA.RightFace,
)
    shadow.storage[shadow.nowned + 2] = zero(eltype(shadow.storage))
    return shadow
end

end # module
