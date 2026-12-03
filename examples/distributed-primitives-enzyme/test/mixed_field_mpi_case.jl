using Enzyme, MPI, SAIGA, Test

# Fixed floating metadata makes this an internally mixed-activity struct.
# It is not an active coefficient of the transfer or the objective.
struct TaggedField
    storage::Vector{Float64}
    boundary_label::Float64
end
struct TaggedAdapter <: SAIGA.AbstractFieldAdapter end
SAIGA.field_adapter(::TaggedField) = TaggedAdapter()
function SAIGA.validate_field(::TaggedAdapter, f::TaggedField)
    f.boundary_label == 7.0 || throw(ArgumentError("fixed metadata lost"))
    SAIGA.validate_field(SAIGA.ContiguousVectorAdapter(),f.storage)
end
SAIGA.communication_shadow(::TaggedAdapter, primal::TaggedField, shadow::TaggedField) =
    TaggedField(shadow.storage,primal.boundary_label)
SAIGA.communication_buffer(::TaggedAdapter, f::TaggedField, face::SAIGA.FieldFace) = zeros(1)
for method in (:pack_owned!, :pack_ghost_shadow!)
    @eval SAIGA.$method(buffer,::TaggedAdapter,f::TaggedField,face::SAIGA.FieldFace) =
        SAIGA.$method(buffer,SAIGA.ContiguousVectorAdapter(),f.storage,face)
end
for method in (:unpack_ghost_copy!, :unpack_ghost_add!, :unpack_owned_add!)
    @eval SAIGA.$method(::TaggedAdapter,f::TaggedField,face::SAIGA.FieldFace,buffer) =
        SAIGA.$method(SAIGA.ContiguousVectorAdapter(),f.storage,face,buffer)
end
SAIGA.clear_ghost_shadow!(::TaggedAdapter,f::TaggedField,face::SAIGA.FieldFace) =
    SAIGA.clear_ghost_shadow!(SAIGA.ContiguousVectorAdapter(),f.storage,face)

function callable_energy(ops, f, seed)
    ops.exchange(f)
    return seed*ops.reduce(sum(abs2,f.storage)/2)
end
function primitive_energy(plans, f, seed)
    SAIGA.exchange!(plans.halo,f)
    return seed*SAIGA.global_sum(plans.reduction,sum(abs2,f.storage)/2)
end

MPI.Init()
runtime = SAIGA.prepare(MPI.COMM_WORLD)
rank,nranks = MPI.Comm_rank(MPI.COMM_WORLD),MPI.Comm_size(MPI.COMM_WORLD)
plans = (halo=SAIGA.prepare(runtime,SAIGA.PeriodicHalo1D()),
    reduction=SAIGA.prepare(runtime,SAIGA.AllreduceSum()))
ops = (exchange=SAIGA.ExchangeOperation(plans.halo),reduce=SAIGA.AllreduceSumOperation(plans.reduction))
@testset "mixed field boundary rank=$rank" begin
    for (f,bundle) in ((callable_energy,ops),(primitive_energy,plans))
        input = TaggedField([0.0,rank+1.0,rank+2.0,0.0],7.0)
        shadow = TaggedField([0.0,0.3,0.3,0.0],0.0)
        view = SAIGA.communication_shadow(TaggedAdapter(),input,shadow)
        @test view.storage === shadow.storage && view.storage !== input.storage
        @test view.boundary_label == 7.0
        for epoch in 1:2
            Enzyme.autodiff(Enzyme.Reverse,f,Enzyme.Active,
                Enzyme.Const(bundle),Enzyme.Duplicated(input,shadow),
                Enzyme.Const(rank == nranks-1 ? 1.0 : 0.0))
            @test shadow.storage ≈ [0.0,0.3+2epoch*(rank+1),0.3+2epoch*(rank+2),0.0]
            @test input.boundary_label == 7.0
        end
    end
end
close(plans.halo); close(plans.reduction); close(runtime)
MPI.Finalize()
