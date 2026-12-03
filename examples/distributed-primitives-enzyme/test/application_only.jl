# Run with --project=@stdlib: the application can execute without SAIGA/MPI/Enzyme.
using Test

include(joinpath(@__DIR__, "..", "src", "DistributedStencilApplication.jl"))
include(joinpath(@__DIR__, "..", "src", "UserDefinedField.jl"))
include(joinpath(@__DIR__, "..", "src", "UserDefinedFieldApplication.jl"))
include(joinpath(@__DIR__, "..", "src", "CartesianFieldApplication.jl"))
include(joinpath(@__DIR__, "..", "src", "MatrixFieldApplication.jl"))

function periodic_copy!(storage)
    storage[1] = storage[end - 1]
    storage[end] = storage[2]
    return nothing
end

values = [0.2, -0.3, 0.7, 1.1]
alpha, beta, gamma = 0.8, -0.2, 0.15
q = @. sin(alpha * values) + beta * values^2 + gamma
expected = sum(eachindex(q)) do i
    left, center, right = q[mod1(i - 1, length(q))], q[i], q[mod1(i + 1, length(q))]
    (center + 0.25 * (left + right))^2 / 2 + 0.05 * cos(left - right)
end
operations = (exchange=periodic_copy!, reduce=identity)
value = DistributedStencilApplication.objective!(
    operations, zeros(length(values) + 2), values, alpha, beta, gamma,
)

input = UserDefinedField.MiniField(vcat(0.0, values, 0.0), length(values))
work = UserDefinedField.MiniField(zeros(length(values) + 2), length(values))
field_operations = (exchange=f -> periodic_copy!(f.storage), reduce=identity)
field_value = UserDefinedFieldApplication.objective!(field_operations, work, input, alpha)
field_q = @. sin(alpha * values) + 0.5 * values^2
field_expected = sum(eachindex(field_q)) do i
    (field_q[i] + 0.25 * (field_q[mod1(i - 1, length(field_q))] +
        field_q[mod1(i + 1, length(field_q))]))^2 / 2
end

@testset "application without distributed/AD packages" begin
    @test value ≈ expected
    @test field_value ≈ field_expected
    let app = CartesianFieldApplication, shape = (3,5), a = 0.8
        input = app.Field2D(fill(0.2, shape .+ 2), shape)
        work = app.Field2D(fill(NaN, shape .+ 2), shape)
        ops = (exchange=app.periodic_faces!, reduce=identity)
        q = sin(a*0.2) + 0.5*0.2^2
        @test app.objective!(ops, work, input, a) ≈ prod(shape) * (2q)^2 / 2
        @test all(isnan, work.storage[[1,end], [1,end]])
    end
    let app = MatrixFieldApplication, shape = (2,3), alpha = 0.7
        exchange = function (f)
            nx,ny = f.shape
            for b in 1:3,a in 1:2
                for j in 2:ny+1
                    app.setentry!(f,app.entry(f,a,b,nx+1,j),a,b,1,j)
                    app.setentry!(f,app.entry(f,a,b,2,j),a,b,nx+2,j)
                end
                for i in 2:nx+1
                    app.setentry!(f,app.entry(f,a,b,i,ny+1),a,b,i,1)
                    app.setentry!(f,app.entry(f,a,b,i,2),a,b,i,ny+2)
                end
            end
        end
        for layout in (Val(:components_first),Val(:sites_first))
            input = app.matrix_field(layout,shape;value=0.2)
            work = app.matrix_field(layout,shape;value=NaN)
            q = sin(alpha*0.2) + 0.1*0.2^2
            expected = prod(shape)*sum(a+0.3b for a in 1:2,b in 1:3)*(2q)^2/2
            @test app.objective!((;exchange,reduce=identity),work,input,alpha) ≈ expected
            @test isnan(app.entry(work,1,1,1,1))
        end
    end
    @test all(id.name ∉ ("SAIGA", "Enzyme", "MPI") for id in keys(Base.loaded_modules))
end
