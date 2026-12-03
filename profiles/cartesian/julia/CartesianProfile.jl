module SAIGACartesian

export CartesianDomain,
       CartesianFootprint,
       halo_widths

"""D-dimensional global Cartesian topology; local storage is application-owned."""
struct CartesianDomain{D}
    global_shape::NTuple{D,Int}
    periodic::NTuple{D,Bool}

    function CartesianDomain(
        global_shape::NTuple{D,Int},
        periodic::NTuple{D,Bool},
    ) where {D}
        D > 0 || throw(ArgumentError("a Cartesian domain needs a dimension"))
        all(>(0), global_shape) || throw(ArgumentError("global extents must be positive"))
        return new{D}(global_shape, periodic)
    end
end

function CartesianDomain(
    global_shape::NTuple{D,Int};
    periodic::NTuple{D,Bool}=ntuple(_ -> true, D),
) where {D}
    return CartesianDomain(global_shape, periodic)
end

"""
Relative data dependencies of one D-dimensional local region.

For example, a pointwise region is `CartesianFootprint((0, 0))`; a 2D
five-point stencil additionally contains `(±1, 0)` and `(0, ±1)`.
"""
struct CartesianFootprint{D}
    offsets::Vector{NTuple{D,Int}}

    function CartesianFootprint(offsets::Vector{NTuple{D,Int}}) where {D}
        D > 0 || throw(ArgumentError("a Cartesian footprint needs a dimension"))
        isempty(offsets) && throw(ArgumentError("a footprint cannot be empty"))
        length(unique(offsets)) == length(offsets) ||
            throw(ArgumentError("a footprint cannot contain duplicate offsets"))
        return new{D}(offsets)
    end
end

function CartesianFootprint(offsets::Vararg{NTuple{D,Int}}) where {D}
    return CartesianFootprint(NTuple{D,Int}[offsets...])
end

"""Return required `(lower, upper)` halo widths in each dimension."""
function halo_widths(footprint::CartesianFootprint{D}) where {D}
    lower = ntuple(D) do dimension
        max(0, -minimum(offset[dimension] for offset in footprint.offsets))
    end
    upper = ntuple(D) do dimension
        max(0, maximum(offset[dimension] for offset in footprint.offsets))
    end
    return (lower=lower, upper=upper)
end

end # module
