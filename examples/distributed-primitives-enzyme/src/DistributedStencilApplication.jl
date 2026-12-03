module DistributedStencilApplication

export objective!

"""
    objective!(operations, work, u, alpha, beta, gamma)

An ordinary mutating Julia function with four numerical inputs
`(u, alpha, beta, gamma)`. `work` is a caller-owned temporary with two ghost
slots. Its incoming contents are completely overwritten, but its shadow is
still internally active because communicated values depend on active inputs.

The caller supplies `operations.exchange(field)` and `operations.reduce(value)`.
This module imports no SAIGA, Enzyme, or MPI and owns the complete workflow.
"""
function objective!(operations, work, u, alpha, beta, gamma)
    length(work) == length(u) + 2 ||
        throw(DimensionMismatch("work needs one ghost slot on each side"))

    for index in eachindex(u)
        value = u[index]
        work[index + 1] = sin(alpha * value) + beta * value^2 + gamma
    end

    operations.exchange(work)

    local_value = zero(eltype(work))
    for index in eachindex(u)
        left = work[index]
        center = work[index + 1]
        right = work[index + 2]
        stencil = center + 0.25 * (left + right)
        local_value += stencil^2 / 2 + 0.05 * cos(left - right)
    end
    return operations.reduce(local_value)
end

end # module
