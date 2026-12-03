module CartesianFieldSAIGAAdapter

import SAIGA
using ..CartesianFieldApplication: Field2D

struct CartesianAdapter <: SAIGA.AbstractFieldAdapter end
SAIGA.field_adapter(::Field2D) = CartesianAdapter()
SAIGA.owned_shape(::CartesianAdapter, field::Field2D) = field.shape
SAIGA.component_shape(::CartesianAdapter, ::Field2D) = ()

function SAIGA.validate_field(::CartesianAdapter, field::Field2D)
    all(>(0), field.shape) && size(field.storage) == field.shape .+ 2 ||
        throw(DimensionMismatch("Field2D needs positive owned extents and one ghost layer"))
    return nothing
end

SAIGA.shadow_like(::CartesianAdapter, field::Field2D) =
    Field2D(similar(field.storage), field.shape)

function SAIGA.zero_shadow!(::CartesianAdapter, field::Field2D)
    fill!(field.storage, zero(eltype(field.storage)))
    return field
end

SAIGA.communication_buffer(::CartesianAdapter, field::Field2D, ::SAIGA.AxisFace{D,S}) where {D,S} =
    similar(field.storage, field.shape[3-D])

# Only this adapter knows the storage indexing. No MPI or Enzyme code belongs here.
function region(field, ::SAIGA.AxisFace{D,S}, ghost) where {D,S}
    n = field.shape[D]
    index = ghost ? (S == -1 ? 1 : n+2) : (S == -1 ? 2 : n+1)
    return D == 1 ? view(field.storage, index, 2:field.shape[2]+1) :
                    view(field.storage, 2:field.shape[1]+1, index)
end

SAIGA.pack_owned!(buffer, ::CartesianAdapter, field::Field2D, face::SAIGA.AxisFace) =
    copyto!(buffer, region(field, face, false))
SAIGA.pack_ghost_shadow!(buffer, ::CartesianAdapter, field::Field2D, face::SAIGA.AxisFace) =
    copyto!(buffer, region(field, face, true))

function SAIGA.unpack_ghost_copy!(::CartesianAdapter, field::Field2D, face::SAIGA.AxisFace, buffer)
    copyto!(region(field, face, true), buffer)
    return field
end

function SAIGA.unpack_ghost_add!(::CartesianAdapter, field::Field2D, face::SAIGA.AxisFace, buffer)
    region(field, face, true) .+= buffer
    return field
end

function SAIGA.unpack_owned_add!(::CartesianAdapter, field::Field2D, face::SAIGA.AxisFace, buffer)
    region(field, face, false) .+= buffer
    return field
end

function SAIGA.clear_ghost_shadow!(::CartesianAdapter, field::Field2D, face::SAIGA.AxisFace)
    fill!(region(field, face, true), zero(eltype(field.storage)))
    return field
end

end # module
