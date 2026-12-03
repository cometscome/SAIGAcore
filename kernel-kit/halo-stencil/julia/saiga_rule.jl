module SAIGAHaloStencilRule

using ..SAIGA
import ..SAIGA: kernel_forward, kernel_objective, kernel_pullback!

export PeriodicLaplacianObjective

"""Reference local rule; an Enzyme rule can later replace `kernel_pullback!`."""
struct PeriodicLaplacianObjective <: SAIGA.AbstractKernelRule end

function kernel_forward(::PeriodicLaplacianObjective, adapter, state)
    result = [
        zeros(typeof(SAIGA.read_owned(adapter, state, rank, 1)),
              SAIGA.local_length(adapter, state, rank))
        for rank in 1:SAIGA.rank_count(adapter, state)
    ]

    for rank in 1:SAIGA.rank_count(adapter, state)
        local_size = SAIGA.local_length(adapter, state, rank)
        for index in 1:local_size
            center = SAIGA.read_owned(adapter, state, rank, index)
            left = index == 1 ?
                   SAIGA.read_halo(adapter, state, rank, :left) :
                   SAIGA.read_owned(adapter, state, rank, index - 1)
            right = index == local_size ?
                    SAIGA.read_halo(adapter, state, rank, :right) :
                    SAIGA.read_owned(adapter, state, rank, index + 1)
            result[rank][index] = 2 * center - left - right
        end
    end
    return result
end

kernel_objective(::PeriodicLaplacianObjective, output) =
    sum(sum(abs2, local_output) for local_output in output) / 2

function kernel_pullback!(::PeriodicLaplacianObjective, adapter, shadow, output)
    # The output cotangent is output itself for J = 1/2 ||output||^2.
    for rank in eachindex(output)
        local_size = length(output[rank])
        for index in 1:local_size
            cotangent = output[rank][index]
            SAIGA.add_owned!(adapter, shadow, rank, index, 2 * cotangent)

            if index == 1
                SAIGA.add_halo!(adapter, shadow, rank, :left, -cotangent)
            else
                SAIGA.add_owned!(adapter, shadow, rank, index - 1, -cotangent)
            end

            if index == local_size
                SAIGA.add_halo!(adapter, shadow, rank, :right, -cotangent)
            else
                SAIGA.add_owned!(adapter, shadow, rank, index + 1, -cotangent)
            end
        end
    end
    return shadow
end

end # module
