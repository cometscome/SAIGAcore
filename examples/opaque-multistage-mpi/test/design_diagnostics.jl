include(joinpath(@__DIR__, "..", "src", "HiddenMultistageApplication.jl"))
using .HiddenMultistageApplication

function stage1_values(values, operator)
    port = operator_port(operator)
    return [evaluate_stage1(port, operator, value) for value in values]
end

function simultaneous_stage2(values, operator)
    port = operator_port(operator)
    return [
        evaluate_stage2(
            port,
            operator,
            values[mod1(index - 1, length(values))],
            values[index],
            values[mod1(index + 1, length(values))],
        )
        for index in eachindex(values)
    ]
end

function naive_inplace_stage2(values, operator, indices)
    port = operator_port(operator)
    result = copy(values)
    for index in indices
        result[index] = evaluate_stage2(
            port,
            operator,
            result[mod1(index - 1, length(result))],
            result[index],
            result[mod1(index + 1, length(result))],
        )
    end
    return result
end

@testset "overwrite semantics require a snapshot or explicit ordering" begin
    values = [0.2, -0.3, 0.7, 1.1, -0.4, 0.6, 0.9, -1.2]
    operator = SecretEvolution(0.2, 0.15, -0.1)
    stage1 = stage1_values(values, operator)
    simultaneous = simultaneous_stage2(stage1, operator)
    forward_order = naive_inplace_stage2(stage1, operator, eachindex(stage1))
    reverse_order = naive_inplace_stage2(stage1, operator, reverse(eachindex(stage1)))

    @test forward_order != simultaneous
    @test reverse_order != simultaneous
    @test forward_order != reverse_order
end
