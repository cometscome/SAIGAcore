module CartesianFieldApplication

export Field2D, make_work!, local_objective, objective!, periodic_faces!

"""Application-owned field, not an AbstractArray. One ghost layer surrounds owned values."""
struct Field2D{A}
    storage::A
    shape::NTuple{2,Int}
end

function make_work!(work::Field2D, input::Field2D, alpha)
    nx, ny = input.shape
    for j in 2:ny+1, i in 2:nx+1
        x = input.storage[i, j]
        work.storage[i, j] = sin(alpha * x) + 0.5 * x^2
    end
    return nothing
end

function local_objective(work::Field2D)
    nx, ny = work.shape
    w = work.storage
    value = zero(eltype(w))
    for j in 2:ny+1, i in 2:nx+1
        y = w[i,j] + 0.25 * (w[i-1,j] + w[i+1,j] + w[i,j-1] + w[i,j+1])
        value += y^2 / 2
    end
    return value
end

function objective!(operations, work::Field2D, input::Field2D, alpha)
    make_work!(work, input, alpha)
    operations.exchange(work)
    return operations.reduce(local_objective(work))
end

"""Sequential capability for exactly the same application. Corners remain untouched."""
function periodic_faces!(field::Field2D)
    nx, ny = field.shape
    w = field.storage
    for j in 2:ny+1
        w[1,j] = w[nx+1,j]
        w[nx+2,j] = w[2,j]
    end
    for i in 2:nx+1
        w[i,1] = w[i,ny+1]
        w[i,ny+2] = w[i,2]
    end
    return nothing
end

end # module
