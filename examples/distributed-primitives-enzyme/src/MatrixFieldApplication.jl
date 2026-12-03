module MatrixFieldApplication

export MatrixField, matrix_field, entry, setentry!, objective!

"""Application-owned real matrix at each site; L selects physical storage order."""
struct MatrixField{L,A}
    storage::A
    shape::NTuple{2,Int}
    components::NTuple{2,Int}
end

function matrix_field(::Val{L}, shape, components=(2,3); value=0.0) where {L}
    L in (:components_first, :sites_first) || error("unknown storage layout")
    dims = L === :components_first ? (components..., (shape .+ 2)...) :
                                    ((shape .+ 2)..., components...)
    data = fill(value, dims)
    return MatrixField{L,typeof(data)}(data, shape, components)
end

@inline entry(f::MatrixField{:components_first}, a,b,i,j) = f.storage[a,b,i,j]
@inline entry(f::MatrixField{:sites_first}, a,b,i,j) = f.storage[i,j,a,b]
@inline function setentry!(f::MatrixField{:components_first}, v,a,b,i,j)
    f.storage[a,b,i,j] = v
    return nothing
end
@inline function setentry!(f::MatrixField{:sites_first}, v,a,b,i,j)
    f.storage[i,j,a,b] = v
    return nothing
end

function objective!(operations, work::MatrixField, input::MatrixField, alpha)
    nx, ny = input.shape
    nr, nc = input.components
    for j in 2:ny+1, i in 2:nx+1, b in 1:nc, a in 1:nr
        x = entry(input,a,b,i,j)
        neighbor_component = entry(input,mod1(a+1,nr),b,i,j)
        setentry!(work, sin(alpha*x) + 0.1*neighbor_component^2, a,b,i,j)
    end
    operations.exchange(work)
    total = 0.0
    for j in 2:ny+1, i in 2:nx+1, b in 1:nc, a in 1:nr
        y = entry(work,a,b,i,j) + 0.25*(entry(work,a,b,i-1,j) +
            entry(work,a,b,i+1,j) + entry(work,a,b,i,j-1) + entry(work,a,b,i,j+1))
        total += (a + 0.3*b) * y^2 / 2
    end
    return operations.reduce(total)
end

end # module
