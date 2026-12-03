using Enzyme, MPI, SAIGA, Test
include(joinpath(@__DIR__, "..", "src", "MatrixFieldApplication.jl"))
include(joinpath(@__DIR__, "..", "src", "MatrixFieldSAIGAAdapter.jl"))
include(joinpath(@__DIR__, "..", "src", "CartesianFieldApplication.jl"))
include(joinpath(@__DIR__, "..", "src", "CartesianFieldSAIGAAdapter.jl"))
include(joinpath(@__DIR__, "..", "src", "SAIGAOperationBinding.jl"))
using .MatrixFieldApplication, .SAIGAOperationBinding

owned_values(f) = [entry(f,a,b,i+1,j+1) for a in 1:f.components[1],
    b in 1:f.components[2], i in 1:f.shape[1], j in 1:f.shape[2]]
label(r,a,b,i,j) = Float64(10000r + 1000i + 100j + 10b + a)
faces = (SAIGA.AxisFace{1,-1}(), SAIGA.AxisFace{1,1}(),
         SAIGA.AxisFace{2,-1}(), SAIGA.AxisFace{2,1}())

function routing_tests(runtime, grid, shape, layout, rank)
    nx,ny = shape
    cx,cy = mod(rank,grid[1]), rank ÷ grid[1]
    # Expected routes are explicit here; do not call the backend's route helper.
    peers = (mod(cx-1,grid[1])+grid[1]*cy, mod(cx+1,grid[1])+grid[1]*cy,
        cx+grid[1]*mod(cy-1,grid[2]), cx+grid[1]*mod(cy+1,grid[2]))
    for update in (SAIGA.OverwriteDestination(), SAIGA.AccumulateDestination())
        f = matrix_field(layout,shape; value=-3.0)
        for j in 1:ny, i in 1:nx, b in 1:3, a in 1:2
            setentry!(f,label(rank,a,b,i,j),a,b,i+1,j+1)
        end
        before = owned_values(f)
        adapter = SAIGA.field_adapter(f)
        @testset "C-PACK local wire order" begin
            for (q,face) in enumerate(faces)
                buffer = SAIGA.communication_buffer(adapter,f,face)
                SAIGA.pack_owned!(buffer,adapter,f,face)
                expected = Float64[]
                for t in 1:(q <= 2 ? ny : nx), b in 1:3, a in 1:2
                    i,j = q == 1 ? (1,t) : q == 2 ? (nx,t) : q == 3 ? (t,1) : (t,ny)
                    push!(expected,label(rank,a,b,i,j))
                end
                @test buffer == expected
            end
        end
        plan = SAIGA.prepare(runtime,SAIGA.PeriodicHalo2D(grid;update),f)
        SAIGA.exchange!(plan,f)
        SAIGA.exchange!(plan,f)
        @testset "C-PACK routed components" begin
            for j in 1:ny, b in 1:3, a in 1:2
                for (q,i,source_i) in ((1,1,nx),(2,nx+2,1))
                    v = label(peers[q],a,b,source_i,j)
                    expected = update isa SAIGA.OverwriteDestination ? v : -3+2v
                    @test entry(f,a,b,i,j+1) == expected
                end
            end
            for i in 1:nx, b in 1:3, a in 1:2
                for (q,j,source_j) in ((3,1,ny),(4,ny+2,1))
                    v = label(peers[q],a,b,i,source_j)
                    expected = update isa SAIGA.OverwriteDestination ? v : -3+2v
                    @test entry(f,a,b,i+1,j) == expected
                end
            end
            @test owned_values(f) == before
            @test all(entry(f,a,b,i,j) == -3 for a in 1:2,b in 1:3,
                      i in (1,nx+2),j in (1,ny+2))
        end
        @testset "C-OVERWRITE C-ACCUMULATE transpose" begin
            v,w,fv,tw = ntuple(_ -> matrix_field(layout,shape),4)
            for k in eachindex(v.storage)
                v.storage[k] = sin(0.17k+rank)
                w.storage[k] = cos(0.23k-rank)
            end
            fv.storage .= v.storage
            tw.storage .= w.storage
            SAIGA.exchange!(plan,fv); SAIGA.exchange!(plan,fv)
            SAIGA.reverse_exchange!(plan,tw); SAIGA.reverse_exchange!(plan,tw)
            comm = SAIGA.communicator(runtime)
            lhs = MPI.Allreduce(sum(fv.storage .* w.storage),MPI.SUM,comm)
            rhs = MPI.Allreduce(sum(v.storage .* tw.storage),MPI.SUM,comm)
            @test lhs ≈ rhs atol=2e-11 rtol=2e-11
            for j in 1:ny+2, i in 1:nx+2, b in 1:3, a in 1:2
                on_x, on_y = i in (1,nx+2), j in (1,ny+2)
                if xor(on_x,on_y)
                    expected = update isa SAIGA.OverwriteDestination ? 0.0 : entry(w,a,b,i,j)
                    @test entry(tw,a,b,i,j) == expected
                elseif on_x && on_y
                    @test entry(tw,a,b,i,j) == entry(w,a,b,i,j)
                end
            end
        end
        close(plan)
    end
end

# Independent serial reference: no custom field, adapter, MPI, or ghost values.
function reference(x,alpha)
    nr,nc,nx,ny = size(x)
    w = similar(x)
    for j in 1:ny,i in 1:nx,b in 1:nc,a in 1:nr
        w[a,b,i,j] = sin(alpha*x[a,b,i,j]) + 0.1*x[mod1(a+1,nr),b,i,j]^2
    end
    total = 0.0
    for j in 1:ny,i in 1:nx,b in 1:nc,a in 1:nr
        y = w[a,b,i,j] + 0.25*(w[a,b,mod1(i-1,nx),j] + w[a,b,mod1(i+1,nx),j] +
            w[a,b,i,mod1(j-1,ny)] + w[a,b,i,mod1(j+1,ny)])
        total += (a+0.3b)*y^2/2
    end
    total
end

function composition_tests(runtime,grid,layout,rank)
    x = [0.2*sin(a+0.3b+0.7i-0.4j) for a in 1:2,b in 1:3,i in 1:4,j in 1:4]
    alpha,h = 0.7,1e-6
    dx = similar(x)
    for k in eachindex(x)
        plus,minus = copy(x),copy(x)
        plus[k] += h; minus[k] -= h
        dx[k] = (reference(plus,alpha)-reference(minus,alpha))/(2h)
    end
    da = (reference(x,alpha+h)-reference(x,alpha-h))/(2h)
    shape = (4,4) .÷ grid
    cx,cy = mod(rank,grid[1]), rank ÷ grid[1]
    ix = cx*shape[1]+1:(cx+1)*shape[1]
    iy = cy*shape[2]+1:(cy+1)*shape[2]
    input,work = ntuple(_ -> matrix_field(layout,shape;value=NaN),2)
    for j in 1:shape[2],i in 1:shape[1],b in 1:3,a in 1:2
        setentry!(input,x[a,b,ix[i],iy[j]],a,b,i+1,j+1)
    end
    dinput,dwork = SAIGA.shadow_like(input),SAIGA.shadow_like(work)
    SAIGA.zero_shadow!(dinput)
    SAIGA.zero_shadow!(dwork)
    halo = SAIGA.prepare(runtime,SAIGA.PeriodicHalo2D(grid),work)
    reduction = SAIGA.prepare(runtime,SAIGA.AllreduceSum())
    ops = bind_operations(halo,reduction)
    buffers = Tuple(b for p in halo.pairs for b in
        (p.buffers.send_left,p.buffers.send_right,p.buffers.recv_left,p.buffers.recv_right))
    @testset "C-COMPOSE matrix nonlinear workspace" begin
        for epoch in 1:2
            SAIGA.zero_shadow!(dwork)
            g,value = SAIGA.autodiff(runtime,objective!,
                SAIGA.output(Enzyme.Active,SAIGA.SingleReplicated(seed_rank=prod(grid)-1)),
                SAIGA.local_argument(Enzyme.Const(ops)),
                SAIGA.workspace(Enzyme.Duplicated(work,dwork)),
                SAIGA.partitioned(Enzyme.Duplicated(input,dinput)),
                SAIGA.replicated(Enzyme.Active(alpha)))
            @test value ≈ reference(x,alpha) atol=1e-12 rtol=1e-12
            @test owned_values(dinput) ≈ epoch .* dx[:,:,ix,iy] atol=2e-7 rtol=2e-7
            @test g[4] ≈ da atol=2e-7 rtol=2e-7
            @test all(iszero,dwork.storage)
        end
    end
    @testset "C-METADATA R-BUFFER matrix" begin
        bad = rank == 0 ? matrix_field(layout,shape,(3,2)) : work
        @test_throws ArgumentError SAIGA.exchange!(halo,bad)
        @test_throws ArgumentError SAIGA.reverse_exchange!(halo,bad)
        count,tag = runtime.open_plans,runtime.next_tag
        if prod(grid) > 1
            # Equal buffer counts, different component meaning: still reject.
            @test_throws ArgumentError SAIGA.prepare(runtime,SAIGA.PeriodicHalo2D(grid),bad)
            scalar = CartesianFieldApplication.Field2D(zeros(shape .+ 2),shape)
            @test_throws ArgumentError SAIGA.prepare(runtime,SAIGA.PeriodicHalo2D(grid),
                rank == 0 ? scalar : work)
        end
        invalid = rank == 0 ? matrix_field(layout,shape,(2,0)) : work
        @test_throws ArgumentError SAIGA.prepare(runtime,SAIGA.PeriodicHalo2D(grid),invalid)
        @test runtime.open_plans == count
        @test runtime.next_tag == tag
        SAIGA.exchange!(halo,work) # rejection did not poison the plan
        @test all(a === b for (a,b) in zip(buffers,Tuple(b for p in halo.pairs for b in
            (p.buffers.send_left,p.buffers.send_right,p.buffers.recv_left,p.buffers.recv_right))))
        @test sum(sizeof,buffers) == 8*4*6*sum(shape)
    end
    close(halo); close(reduction)
end

MPI.Init()
world = MPI.COMM_WORLD
rank,nranks = MPI.Comm_rank(world),MPI.Comm_size(world)
for grid in ((px,nranks÷px) for px in 1:nranks if nranks%px == 0)
    runtime = SAIGA.prepare(world)
    @testset "matrix contracts grid=$grid rank=$rank" begin
        for orientation in (0,1)
            layout = Val(iseven(rank+orientation) ? :components_first : :sites_first)
            routing_tests(runtime,grid,(2,3),layout,rank)
            routing_tests(runtime,grid,(1,1),layout,rank)
        end
        layout = Val(iseven(rank) ? :components_first : :sites_first)
        composition_tests(runtime,grid,layout,rank)
        @test runtime.open_plans == 0
    end
    close(runtime)
end
MPI.Barrier(world)
MPI.Finalize()
