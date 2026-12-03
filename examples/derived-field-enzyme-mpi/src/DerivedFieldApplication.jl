module DerivedFieldApplication

export DerivedParameters,
       make_q!,
       stencil_objective!,
       producer_footprint,
       stencil_footprint

# This application module intentionally imports neither SAIGA, Enzyme, nor MPI.

"""Parameters of the hidden producer and stencil formulas."""
struct DerivedParameters{T}
    producer_scale::T
    stencil_scale::T
end

producer_footprint(::DerivedParameters) = (0,)
stencil_footprint(::DerivedParameters) = (-1, 0, 1)

_produce(value, scale) = sin(value) + scale * value^2 + 0.03 * cos(2 * value)

_stencil(left, center, right, scale) =
    center^2 + scale * left * right + 0.1 * sin(left - right)

"""
    make_q!(q, u, parameters)

Create the owned part of a derived field `q` from the owned input field `u`.
`q[1]` and `q[end]` are ghost slots and are deliberately left untouched.
"""
function make_q!(q, u, parameters::DerivedParameters)
    length(q) == length(u) + 2 ||
        throw(DimensionMismatch("q must contain two ghost slots"))
    for index in eachindex(u)
        q[index + 1] = _produce(u[index], parameters.producer_scale)
    end
    return nothing
end

"""
    stencil_objective!(v, q, parameters, seed)

Apply a nearest-neighbor stencil to the derived field and return a seeded
local objective. The scalar `seed` models the cotangent broadcast by the
transpose of the global sum reduction.
"""
function stencil_objective!(v, q, parameters::DerivedParameters, seed)
    length(q) == length(v) + 2 ||
        throw(DimensionMismatch("q must contain two ghost slots"))
    total = zero(eltype(v))
    for index in eachindex(v)
        value = _stencil(
            q[index],
            q[index + 1],
            q[index + 2],
            parameters.stencil_scale,
        )
        v[index] = value
        total += value^2 / 2
    end
    return seed * total
end

end # module
