using Enzyme, MPI, SAIGA, Test

include(joinpath(@__DIR__, "..", "src", "CartesianFieldApplication.jl"))
include(joinpath(@__DIR__, "..", "src", "CartesianFieldSAIGAAdapter.jl"))
include(joinpath(@__DIR__, "..", "src", "SAIGAOperationBinding.jl"))
using .CartesianFieldApplication, .SAIGAOperationBinding

owned(f) = view(f.storage, 2:f.shape[1]+1, 2:f.shape[2]+1)
field(shape, value=0.0) = Field2D(fill(value, shape .+ 2), shape)
corners(f) = f.storage[[1,end], [1,end]]

# Independent reference: no SAIGA, MPI, adapter, or ghost storage.
function reference(x, alpha)
    nx, ny = size(x)
    w = @. sin(alpha * x) + 0.5 * x^2
    value = 0.0
    for j in 1:ny, i in 1:nx
        y = w[i,j] + 0.25 * (w[mod1(i-1,nx),j] + w[mod1(i+1,nx),j] +
                            w[i,mod1(j-1,ny)] + w[i,mod1(j+1,ny)])
        value += y^2 / 2
    end
    return value
end

function finite_difference(x, alpha)
    h = 1e-6
    dx = similar(x)
    for k in eachindex(x)
        plus, minus = copy(x), copy(x)
        plus[k] += h
        minus[k] -= h
        dx[k] = (reference(plus, alpha) - reference(minus, alpha)) / (2h)
    end
    da = (reference(x, alpha+h) - reference(x, alpha-h)) / (2h)
    return dx, da
end

function differentiate(runtime, operations, work, input, dwork, dinput, alpha;
                       input_active=true, alpha_active=true, seed=0)
    SAIGA.autodiff(runtime, objective!,
        SAIGA.output(Enzyme.Active, SAIGA.SingleReplicated(seed_rank=seed)),
        SAIGA.local_argument(Enzyme.Const(operations)),
        SAIGA.workspace(Enzyme.Duplicated(work, dwork)),
        SAIGA.partitioned(input_active ? Enzyme.Duplicated(input, dinput) : Enzyme.Const(input)),
        SAIGA.replicated(alpha_active ? Enzyme.Active(alpha) : Enzyme.Const(alpha)))
end

function buffer_arrays(halo)
    Tuple(b for p in halo.pairs for b in
        (p.buffers.send_left, p.buffers.send_right, p.buffers.recv_left, p.buffers.recv_right))
end

function check_transfer(runtime, grid, shape, rank)
    for update in (SAIGA.OverwriteDestination(), SAIGA.AccumulateDestination())
        v = field(shape)
        w = field(shape)
        for k in eachindex(v.storage)
            v.storage[k] = sin(0.31*k + 0.7*rank)
            w.storage[k] = cos(0.23*k - 0.4*rank)
        end
        plan = SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D(grid; update), v)
        fv = Field2D(copy(v.storage), shape)
        tw = Field2D(copy(w.storage), shape)
        # Two applications test in-place accumulation and repeated plan reuse.
        SAIGA.exchange!(plan, fv)
        SAIGA.exchange!(plan, fv)
        SAIGA.reverse_exchange!(plan, tw)
        SAIGA.reverse_exchange!(plan, tw)
        lhs = MPI.Allreduce(sum(fv.storage .* w.storage), MPI.SUM, SAIGA.communicator(runtime))
        rhs = MPI.Allreduce(sum(v.storage .* tw.storage), MPI.SUM, SAIGA.communicator(runtime))
        @test lhs ≈ rhs atol=2e-12 rtol=2e-12
        @test corners(fv) == corners(v)
        @test corners(tw) == corners(w)
        for face in (SAIGA.AxisFace{1,-1}(), SAIGA.AxisFace{1,1}(),
                     SAIGA.AxisFace{2,-1}(), SAIGA.AxisFace{2,1}())
            got = CartesianFieldSAIGAAdapter.region(tw, face, true)
            before = CartesianFieldSAIGAAdapter.region(w, face, true)
            @test got == (update isa SAIGA.OverwriteDestination ? zero(before) : before)
        end
        @test all(p.operation_count == 4 for p in plan.pairs)
        close(plan)
    end
end

function run_grid(grid, world)
    rank, nranks = MPI.Comm_rank(world), MPI.Comm_size(world)
    runtime = SAIGA.prepare(world)
    global_shape = (8, 12)
    shape = global_shape .÷ grid
    cx, cy = mod(rank, grid[1]), rank ÷ grid[1]
    ix = cx*shape[1]+1:(cx+1)*shape[1]
    iy = cy*shape[2]+1:(cy+1)*shape[2]
    x = [sin(0.17*i + 0.29*j) + 0.02*i - 0.03*j
         for i in 1:global_shape[1], j in 1:global_shape[2]]
    alpha = 0.8
    expected_value = reference(x, alpha)
    expected_dx, expected_da = finite_difference(x, alpha)
    input = field(shape, NaN)
    owned(input) .= x[ix,iy]
    work = field(shape, NaN)
    dinput, dwork = SAIGA.shadow_like(input), SAIGA.shadow_like(work)
    SAIGA.zero_shadow!(dinput)
    SAIGA.zero_shadow!(dwork)
    halo = SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D(grid), work)
    reduction = SAIGA.prepare(runtime, SAIGA.AllreduceSum())
    operations = bind_operations(halo, reduction)
    buffers = buffer_arrays(halo)

    @testset "2D grid=$grid rank=$rank" begin
        @test !(input isa AbstractArray)
        @test SAIGA.cartesian_coordinates(halo) == (cx,cy)
        @test MPI.Comm_compare(SAIGA.communicator(runtime), world) == MPI.CONGRUENT
        # Check actual face routing, separately from the gradient check.
        probe = Field2D(copy(input.storage), shape)
        operations.exchange(probe)
        @test probe.storage[1,2:end-1] == x[mod1(first(ix)-1,global_shape[1]),iy]
        @test probe.storage[end,2:end-1] == x[mod1(last(ix)+1,global_shape[1]),iy]
        @test probe.storage[2:end-1,1] == x[ix,mod1(first(iy)-1,global_shape[2])]
        @test probe.storage[2:end-1,end] == x[ix,mod1(last(iy)+1,global_shape[2])]
        @test all(isnan, corners(probe))
        @test owned(probe) == owned(input)

        for iteration in 1:3
            # Only workspace shadows reset. Requested input shadows accumulate.
            SAIGA.zero_shadow!(dwork)
            gradients, value = differentiate(runtime, operations, work, input,
                dwork, dinput, alpha; seed=nranks-1)
            @test value ≈ expected_value atol=3e-12 rtol=3e-12
            @test owned(dinput) ≈ iteration .* expected_dx[ix,iy] atol=2e-7 rtol=2e-7
            @test gradients[4] ≈ expected_da atol=2e-7 rtol=2e-7
            @test all(iszero, dwork.storage)
            @test all(isnan, corners(work))
            @test owned(input) == x[ix,iy]
            @test all(a === b for (a,b) in zip(buffers, buffer_arrays(halo)))
        end
        # Activity can change without editing the application or custom rules.
        SAIGA.zero_shadow!(dinput)
        SAIGA.zero_shadow!(dwork)
        g, val = differentiate(runtime, operations, work, input, dwork, dinput,
            alpha; input_active=false)
        @test val ≈ expected_value
        @test g[4] ≈ expected_da atol=2e-7 rtol=2e-7
        @test all(iszero, dinput.storage)
        @test all(iszero, dwork.storage)
        SAIGA.zero_shadow!(dwork)
        g, val = differentiate(runtime, operations, work, input, dwork, dinput,
            alpha; alpha_active=false)
        @test val ≈ expected_value
        @test g[4] === nothing
        @test owned(dinput) ≈ expected_dx[ix,iy] atol=2e-7 rtol=2e-7
        @test all(iszero, dwork.storage)

        # All ranks reject, including when only rank zero supplies a changed shape.
        bad = rank == 0 ? field(shape .+ (1,0)) : work
        @test_throws ArgumentError SAIGA.exchange!(halo, bad)
        @test_throws ArgumentError SAIGA.reverse_exchange!(halo, bad)
        @test_throws ArgumentError close(runtime)
        @test isopen(halo)
        @test all(a === b for (a,b) in zip(buffers, buffer_arrays(halo)))
        check_transfer(runtime, grid, shape, rank)
        check_transfer(runtime, grid, (1,1), rank)  # coincident owned boundary faces

        # Resource counts and tag allocator remain unchanged after prepare failures.
        count, tag = runtime.open_plans, runtime.next_tag
        @test_throws ArgumentError SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D((0,nranks)), work)
        @test_throws ArgumentError SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D((nranks+1,1)), work)
        invalid_storage = rank == 0 ? Field2D(zeros(shape...), shape) : work
        @test_throws ArgumentError SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D(grid), invalid_storage)
        unsupported = rank == 0 ? field(shape, 0.0f0) : work
        @test_throws ArgumentError SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D(grid), unsupported)
        if nranks > 1
            @test_throws ArgumentError SAIGA.prepare(runtime,
                SAIGA.PeriodicHalo2D(rank == 0 ? (0,nranks) : grid), work)
            @test_throws ArgumentError SAIGA.prepare(runtime, SAIGA.PeriodicHalo2D(grid),
                rank == 0 ? field(shape .+ (1,1)) : work)
        end
        @test runtime.open_plans == count
        @test runtime.next_tag == tag

        # Warmed allocation totals are NOT peak live memory or tape size.
        objective!(operations, work, input, alpha)
        SAIGA.zero_shadow!(dinput)
        SAIGA.zero_shadow!(dwork)
        differentiate(runtime, operations, work, input, dwork, dinput, alpha)
        SAIGA.zero_shadow!(dinput)
        SAIGA.zero_shadow!(dwork)
        forward_bytes = @allocated objective!(operations, work, input, alpha)
        ad_bytes = @allocated differentiate(runtime, operations, work, input, dwork, dinput, alpha)
        @test all(a === b for (a,b) in zip(buffers, buffer_arrays(halo)))
        @test sum(sizeof, buffers) == 8 * 4 * sum(shape)
        # Inspect the backend's actual split tape without inventing a local pullback.
        annotations = (Enzyme.Const(operations), Enzyme.Duplicated(work,dwork),
            Enzyme.Duplicated(input,dinput), Enzyme.Active(alpha))
        fw, bw = Enzyme.autodiff_thunk(Enzyme.ReverseSplitWithPrimal,
            Enzyme.Const{typeof(objective!)}, Enzyme.Active, map(typeof,annotations)...)
        SAIGA.zero_shadow!(dwork)
        tape, primal, _ = fw(Enzyme.Const(objective!), annotations...)
        # Includes objects reachable from the tape; not exclusive tape storage.
        tape_reachable_bytes = Base.summarysize(tape)
        bw(Enzyme.Const(objective!), annotations..., rank == 0 ? 1.0 : 0.0, tape)
        @test primal ≈ expected_value
        @test all(iszero, dwork.storage)
        println("METRICS grid=$grid rank=$rank owned_bytes=$(8*prod(shape)) " *
            "workspace_bytes=$(sizeof(work.storage)) shadow_bytes=$(sizeof(dinput.storage)+sizeof(dwork.storage)) " *
            "face_buffer_bytes=$(sum(sizeof,buffers)) forward_alloc_bytes=$forward_bytes " *
            "ad_alloc_bytes=$ad_bytes tape_reachable_bytes=$tape_reachable_bytes")
    end
    close(halo)
    close(halo) # idempotent
    @test_throws ArgumentError SAIGA.exchange!(halo, work)
    close(reduction)
    @test runtime.open_plans == 0
    close(runtime)
end

initialized_here = !MPI.Initialized()
initialized_here && MPI.Init()
world = MPI.COMM_WORLD
nranks = MPI.Comm_size(world)
grids = [(px, nranks ÷ px) for px in 1:nranks if nranks % px == 0]
for grid in grids
    run_grid(grid, world)
end
tag_runtime = SAIGA.prepare(world; first_tag=MPI.tag_ub()-6)
@test_throws ArgumentError SAIGA.prepare(tag_runtime, SAIGA.PeriodicHalo2D((nranks,1)), field((2,3)))
@test tag_runtime.open_plans == 0
close(tag_runtime)
MPI.Barrier(world)
initialized_here && MPI.Finalize()
