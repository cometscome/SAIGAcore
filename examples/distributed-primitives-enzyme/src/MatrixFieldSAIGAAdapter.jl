module MatrixFieldSAIGAAdapter

import SAIGA
using ..MatrixFieldApplication: MatrixField, matrix_field, entry, setentry!

struct MatrixAdapter <: SAIGA.AbstractFieldAdapter end
SAIGA.field_adapter(::MatrixField) = MatrixAdapter()
SAIGA.owned_shape(::MatrixAdapter, f::MatrixField) = f.shape
SAIGA.component_shape(::MatrixAdapter, f::MatrixField) = f.components

function SAIGA.validate_field(::MatrixAdapter, f::MatrixField{L}) where {L}
    L in (:components_first, :sites_first) || throw(ArgumentError("unsupported matrix layout"))
    all(>(0), f.shape) && all(>(0), f.components) ||
        throw(DimensionMismatch("positive lattice and component extents required"))
    expected = L === :components_first ? (f.components..., (f.shape .+ 2)...) :
                                        ((f.shape .+ 2)..., f.components...)
    size(f.storage) == expected || throw(DimensionMismatch("matrix storage shape"))
    return nothing
end

SAIGA.shadow_like(::MatrixAdapter, f::MatrixField{L}) where {L} =
    matrix_field(Val(L), f.shape, f.components; value=zero(eltype(f.storage)))
function SAIGA.zero_shadow!(::MatrixAdapter, f::MatrixField)
    fill!(f.storage, zero(eltype(f.storage)))
    return f
end
SAIGA.communication_buffer(::MatrixAdapter, f::MatrixField, ::SAIGA.AxisFace{D,S}) where {D,S} =
    Vector{eltype(f.storage)}(undef, prod(f.components)*f.shape[3-D])

function face_indices(f, ::SAIGA.AxisFace{D,S}, ghost, t) where {D,S}
    boundary = ghost ? (S == -1 ? 1 : f.shape[D]+2) : (S == -1 ? 2 : f.shape[D]+1)
    return D == 1 ? (boundary,t+1) : (t+1,boundary)
end

# Wire order is logical (row, column, face site), independent of storage layout.
function pack!(buffer, f, face::SAIGA.AxisFace{D}, ghost) where {D}
    k = 0
    for t in 1:f.shape[3-D], b in 1:f.components[2], a in 1:f.components[1]
        i,j = face_indices(f,face,ghost,t)
        buffer[k += 1] = entry(f,a,b,i,j)
    end
    return buffer
end

function unpack!(f, face::SAIGA.AxisFace{D}, buffer, ghost, add) where {D}
    k = 0
    for t in 1:f.shape[3-D], b in 1:f.components[2], a in 1:f.components[1]
        i,j = face_indices(f,face,ghost,t)
        v = buffer[k += 1]
        setentry!(f, add ? entry(f,a,b,i,j)+v : v, a,b,i,j)
    end
    return f
end

SAIGA.pack_owned!(buffer, ::MatrixAdapter, f::MatrixField, face::SAIGA.AxisFace) =
    pack!(buffer,f,face,false)
SAIGA.pack_ghost_shadow!(buffer, ::MatrixAdapter, f::MatrixField, face::SAIGA.AxisFace) =
    pack!(buffer,f,face,true)
SAIGA.unpack_ghost_copy!(::MatrixAdapter, f::MatrixField, face::SAIGA.AxisFace, buffer) =
    unpack!(f,face,buffer,true,false)
SAIGA.unpack_ghost_add!(::MatrixAdapter, f::MatrixField, face::SAIGA.AxisFace, buffer) =
    unpack!(f,face,buffer,true,true)
SAIGA.unpack_owned_add!(::MatrixAdapter, f::MatrixField, face::SAIGA.AxisFace, buffer) =
    unpack!(f,face,buffer,false,true)

function SAIGA.clear_ghost_shadow!(::MatrixAdapter, f::MatrixField, face::SAIGA.AxisFace{D}) where {D}
    for t in 1:f.shape[3-D], b in 1:f.components[2], a in 1:f.components[1]
        i,j = face_indices(f,face,true,t)
        setentry!(f,zero(eltype(f.storage)),a,b,i,j)
    end
    return f
end

end # module
