using SAIGA,Enzyme,MPI,Test
MPI.Init()
runtime=SAIGA.prepare(MPI.COMM_WORLD)
rank=MPI.Comm_rank(SAIGA.communicator(runtime))
nranks=MPI.Comm_size(SAIGA.communicator(runtime))
halo=SAIGA.prepare(runtime,SAIGA.PeriodicHalo1D())
reduction=SAIGA.prepare(runtime,SAIGA.AllreduceSum())
ops=(exchange=SAIGA.ExchangeOperation(halo),reduce=SAIGA.AllreduceSumOperation(reduction))
struct UnsupportedRuntimeAdapter <: SAIGA.AbstractFieldAdapter end

function conditional_energy(ops,x,y,choose_x)
    field=choose_x ? x : y
    ops.exchange(field)
    value=0.0
    for i in eachindex(field)
        value+=field[i]^2/2
    end
    ops.reduce(value)
end

function run_case(ops,runtime,x,dx,y,choose_x;runtime_activity=true)
    SAIGA.autodiff(runtime,conditional_energy,
        SAIGA.output(Enzyme.Active,SAIGA.SingleReplicated(seed_rank=nranks-1)),
        SAIGA.local_argument(Enzyme.Const(ops)),
        SAIGA.partitioned(Enzyme.Duplicated(x,dx)),
        SAIGA.partitioned(Enzyme.Const(y)),
        SAIGA.local_argument(Enzyme.Const(choose_x));runtime_activity)
end

@testset "runtime activity and transfer safety rank=$rank" begin
    x=[0.,1.,2.,3.,4.,0.];dx=zeros(6);y=[-9.,5.,6.,7.,8.,-9.]
    g,value=run_case(ops,runtime,x,dx,y,true)
    @test dx ≈ [0.,2.,2.,3.,8.,0.]
    @test value ≈ nranks*(1+4+9+16+16+1)/2
    @test y==[-9.,5.,6.,7.,8.,-9.]
    # Runtime-inactive transfer alias: reject, never write gradients to primal.
    beforex,beforey=copy(x),copy(y)
    @test_throws ArgumentError run_case(ops,runtime,x,dx,y,false)
    @test x==beforex && y==beforey
    if nranks>1
        @test_throws ArgumentError run_case(ops,runtime,x,dx,y,rank==0)
        @test x==beforex && y==beforey
        @test_throws ArgumentError run_case(ops,runtime,x,dx,y,true;runtime_activity=rank==0)
        @test x==beforex && y==beforey
    end
    @test !SAIGA.communication_storage_disjoint(SAIGA.ContiguousVectorAdapter(),x,x)
    # Unsupported adapters default to rejecting the optional runtime mode.
    @test !SAIGA.communication_storage_disjoint(UnsupportedRuntimeAdapter(),x,dx)
end
close(halo);close(reduction);close(runtime)
MPI.Barrier(MPI.COMM_WORLD);MPI.Finalize()
