using Enzyme, MPI, SAIGA

include(joinpath(@__DIR__, "src", "CartesianFieldApplication.jl"))
include(joinpath(@__DIR__, "src", "CartesianFieldSAIGAAdapter.jl"))
include(joinpath(@__DIR__, "src", "SAIGAOperationBinding.jl"))
using .CartesianFieldApplication, .SAIGAOperationBinding

function main()
    world = MPI.COMM_WORLD
    rank, nranks = MPI.Comm_rank(world), MPI.Comm_size(world)
    length(ARGS) in (0,2) || error("usage: cartesian_2d.jl [px py]")
    grid = isempty(ARGS) ? (nranks,1) : (parse(Int,ARGS[1]), parse(Int,ARGS[2]))
    all(>(0), grid) && prod(big.(grid)) == nranks || error("px * py must equal rank count")
    global_shape = (8,12)
    all(iszero, global_shape .% grid) || error("grid must divide the 8 × 12 global lattice")
    shape = global_shape .÷ grid
    cx, cy = mod(rank,grid[1]), rank ÷ grid[1]

    # Application-owned arrays. Ghosts are not independent differentiation inputs.
    input = Field2D(fill(NaN, shape .+ 2), shape)
    work = Field2D(fill(NaN, shape .+ 2), shape)
    for j in 1:shape[2], i in 1:shape[1]
        gi, gj = cx*shape[1]+i, cy*shape[2]+j
        input.storage[i+1,j+1] = sin(0.17*gi + 0.29*gj) + 0.02*gi - 0.03*gj
    end
    dinput, dwork = SAIGA.shadow_like(input), SAIGA.shadow_like(work)
    SAIGA.zero_shadow!(dinput)
    SAIGA.zero_shadow!(dwork)

    runtime = SAIGA.prepare(world)
    halo = reduction = nothing
    try
        halo = SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D(grid), work)
        reduction = SAIGA.prepare(runtime, SAIGA.AllreduceSum())
        operations = bind_operations(halo, reduction)
        gradients, value = SAIGA.autodiff(
            runtime, objective!,
            SAIGA.output(Enzyme.Active, SAIGA.SingleReplicated(seed_rank=0)),
            SAIGA.local_argument(Enzyme.Const(operations)),
            SAIGA.workspace(Enzyme.Duplicated(work,dwork)),
            SAIGA.partitioned(Enzyme.Duplicated(input,dinput)),
            SAIGA.replicated(Enzyme.Active(0.8)),
        )
        # Each rank owns its slice of dinput. Alpha's gradient is already assembled.
        local_norm2 = sum(abs2, view(dinput.storage, 2:shape[1]+1, 2:shape[2]+1))
        norm_dx = sqrt(MPI.Allreduce(local_norm2, MPI.SUM, world))
        if rank == 0
            println("grid=$grid, global lattice=$global_shape")
            println("objective = $value")
            println("d objective / d alpha = $(gradients[4])")
            println("norm(d objective / d input) = $norm_dx")
        end
    finally
        isnothing(halo) || close(halo)
        isnothing(reduction) || close(reduction)
        close(runtime)
    end
end

MPI.Init()
try
    main()
finally
    MPI.Finalize()
end
