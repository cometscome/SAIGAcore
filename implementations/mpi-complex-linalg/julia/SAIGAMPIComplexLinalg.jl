module SAIGAMPIComplexLinalg
using Enzyme
const Rules=Enzyme.EnzymeRules
const LIB=get(ENV,"SAIGA_MPI_LINALG_LIBRARY",normpath(joinpath(@__DIR__,"../build/libsaiga_mpi_linalg.so")))
export Plan, apply!, sum!
struct Plan
    handle::UInt64
    info::Vector{Cint}
    lengths::Vector{Cint}
end
function check(c)
    c==0 || throw(ArgumentError(unsafe_string(ccall((:saiga_mpi_error,LIB),Cstring,()))))
end
function Plan(h::UInt64)
    info=zeros(Cint,6); len=zeros(Cint,5)
    check(ccall((:saiga_mpi_info,LIB),Cint,(UInt64,Ptr{Cint},Ptr{Cint}),h,info,len))
    Plan(h,info,len)
end
shadow(x::Union{Duplicated,DuplicatedNoNeed})=x.dval
shadow(x::MixedDuplicated)=x.dval[]
isactive(x)=!(x isa Const)
validate(p,ok)=check(ccall((:saiga_mpi_validate,LIB),Cint,(UInt64,Cint),p.handle,ok))
function shapes(p,args)
    validate(p,all(i->length(args[i])==p.lengths[i],1:5))
end
function apply!(p::Plan,a::Vector{ComplexF64},b::Vector{ComplexF64},u::Vector{ComplexF64},s::Vector{Float64},v::Vector{ComplexF64})
    shapes(p,(a,b,u,s,v))
    check(ccall((:saiga_mpi_apply_checked,LIB),Cint,(UInt64,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid}),p.handle,a,b,u,s,v))
    nothing
end
function annotated(config,p,args)
    ok=Rules.width(config)==1 && all(i->length(args[i].val)==p.lengths[i],1:5)
    needed=p.info[3]==3 ? (1,3,4,5) : p.info[3]==1 ? (1,2,3) : (1,3)
    for i in needed
        x=args[i]
        if x isa Const
            ok &= i<=2
        elseif x isa Union{Duplicated,DuplicatedNoNeed,MixedDuplicated}
            ok &= typeof(shadow(x))==typeof(x.val) && size(shadow(x))==size(x.val)
            ok &= !any(j->Base.mightalias(shadow(x),args[j].val),needed)
        else
            ok=false
        end
    end
    validate(p,ok)
end
function Rules.forward(config::Rules.FwdConfig,::Const{typeof(apply!)},::Type{<:Const},p::Const,a::Annotation,b::Annotation,u::Annotation,s::Annotation,v::Annotation)
    args=(a,b,u,s,v); annotated(config,p.val,args)
    d=map(x->x isa Const ? zero(x.val) : shadow(x),args)
    check(ccall((:saiga_mpi_jvp_checked,LIB),Cint,(UInt64,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cvoid},Ptr{Cvoid}),p.val.handle,a.val,d[1],b.val,d[2],u.val,d[3],s.val,d[4],v.val,d[5]))
    nothing
end
function Rules.augmented_primal(config::Rules.RevConfig,::Const{typeof(apply!)},::Type{<:Const},p::Const,a::Annotation,b::Annotation,u::Annotation,s::Annotation,v::Annotation)
    args=(a,b,u,s,v); annotated(config,p.val,args)
    d=map(x->x isa Const ? zero(x.val) : shadow(x),args)
    t=ccall((:saiga_mpi_aug_checked,LIB),UInt64,(UInt64,Ptr{Cvoid},Ptr{Cvoid},Cint,Ptr{Cvoid},Ptr{Cvoid},Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cvoid},Ptr{Cvoid}),p.val.handle,a.val,d[1],isactive(a),b.val,d[2],isactive(b),u.val,d[3],s.val,d[4],v.val,d[5])
    t==0 && check(1)
    Rules.AugmentedReturn(nothing,nothing,(t,d))
end
function Rules.reverse(config::Rules.RevConfig,::Const{typeof(apply!)},::Type{<:Const},tape,p::Const,a::Annotation,b::Annotation,u::Annotation,s::Annotation,v::Annotation)
    t,d=tape
    check(ccall((:saiga_mpi_rev_checked,LIB),Cint,(UInt64,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid}),t,d[1],d[2],d[3],d[4],d[5]))
    (nothing,nothing,nothing,nothing,nothing,nothing)
end
function sum!(p::Plan,x::Vector{Float64},y::Vector{Float64})
    validate(p,length(x)==length(y)==1 && !Base.mightalias(x,y))
    ccall((:saiga_mpi_sum,LIB),Cvoid,(UInt64,Ptr{Cdouble},Ptr{Cdouble}),p.handle,x,y)
    nothing
end
function sum_annotations(config,p,x,y)
    ok=Rules.width(config)==1 && length(x.val)==length(y.val)==1
    for z in (x,y)
        if z isa Const
            ok &= z !== y
        elseif z isa Union{Duplicated,DuplicatedNoNeed,MixedDuplicated}
            ok &= shadow(z) isa Vector{Float64} && length(shadow(z))==1
            ok &= !Base.mightalias(shadow(z),x.val) && !Base.mightalias(shadow(z),y.val)
        else
            ok=false
        end
    end
    validate(p,ok)
end
function Rules.forward(config::Rules.FwdConfig,::Const{typeof(sum!)},::Type{<:Const},p::Const,x::Annotation,y::Annotation)
    sum_annotations(config,p.val,x,y)
    dx=x isa Const ? x.val : shadow(x)
    ccall((:saiga_mpi_sum_fwd,LIB),Cvoid,(UInt64,UInt64,Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble}),p.val.handle,p.val.handle,x.val,dx,y.val,shadow(y))
    nothing
end
function Rules.augmented_primal(config::Rules.RevConfig,::Const{typeof(sum!)},::Type{<:Const},p::Const,x::Annotation,y::Annotation)
    sum_annotations(config,p.val,x,y)
    dx=x isa Const ? x.val : shadow(x)
    t=ccall((:saiga_mpi_sum_aug,LIB),Ptr{Cvoid},(UInt64,UInt64,Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble}),p.val.handle,p.val.handle,x.val,dx,y.val,shadow(y))
    Rules.AugmentedReturn(nothing,nothing,t)
end
function Rules.reverse(config::Rules.RevConfig,::Const{typeof(sum!)},::Type{<:Const},t,p::Const,x::Annotation,y::Annotation)
    dx=x isa Const ? x.val : shadow(x)
    ccall((:saiga_mpi_sum_rev,LIB),Cvoid,(UInt64,UInt64,Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cdouble},Ptr{Cvoid}),p.val.handle,p.val.handle,x.val,dx,y.val,shadow(y),t)
    (nothing,nothing,nothing)
end
end
