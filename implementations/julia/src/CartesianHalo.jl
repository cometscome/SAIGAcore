export PeriodicHalo2D, AxisFace, owned_shape, component_shape, cartesian_coordinates

"""
Periodic, width-one, face-only halo on a two-dimensional process grid.

Ranks are numbered `cx + process_grid[1] * cy`, with zero-based coordinates.
Corners are NOT exchanged. Prepare collectively with an example field:
`prepare(runtime, PeriodicHalo2D((px, py)), field)`.
The implementation accepts CPU Float64 face buffers and fixed local/component
shapes. Component indices vary fastest in the wire order, then face sites.
Neighboring face lengths and component shapes are checked at prepare.
"""
struct PeriodicHalo2D{U<:DestinationUpdate}
    process_grid::NTuple{2,Int}
    update::U
end

PeriodicHalo2D(grid::NTuple{2,Int}; update::DestinationUpdate=OverwriteDestination()) =
    PeriodicHalo2D(grid, update)
destination_update(specification::PeriodicHalo2D) = specification.update

"""A width-one owned/ghost face: axis 1 or 2, side -1 or +1; excludes corners."""
struct AxisFace{Axis,Side} <: FieldFace
    function AxisFace{Axis,Side}() where {Axis,Side}
        Axis in (1, 2) || throw(ArgumentError("AxisFace axis must be 1 or 2"))
        Side in (-1, 1) || throw(ArgumentError("AxisFace side must be -1 or +1"))
        return new{Axis,Side}()
    end
end

"""Owned extents, excluding ghosts; supplied by a Cartesian field adapter."""
function owned_shape end

"""
Logical component extents per Cartesian site: () for scalar, (rows, cols) for
matrix. Required from 2D adapters, independent of physical storage order.
Pack the first component index fastest, then remaining component indices,
then increasing face-site coordinate. See spec/050-communication-adjoint.md.
"""
function component_shape end

"""Zero-based process coordinates of a prepared Cartesian halo."""
function cartesian_coordinates end
