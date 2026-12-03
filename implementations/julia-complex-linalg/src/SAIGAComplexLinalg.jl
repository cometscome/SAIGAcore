module SAIGAComplexLinalg
using Enzyme
export matmul!, qr_q!, svd!
const Rules = Enzyme.EnzymeRules
const LIB = get(ENV,"SAIGA_COMPLEX_LINALG_LIBRARY",normpath(joinpath(@__DIR__,"../../complex-linalg/build/libsaiga_complex_linalg.so")))
const Dup = Union{Duplicated,DuplicatedNoNeed,MixedDuplicated}
const counters = ntuple(_->Threads.Atomic{Int}(0),3)
rule_counts() = map(x->x[],counters) # forward, augmented, reverse diagnostics
shadow(x::Union{Duplicated,DuplicatedNoNeed}) = x.dval
shadow(x::MixedDuplicated) = x.dval[]
check(code) = code == 0 ? nothing : throw(ArgumentError(unsafe_string(ccall((:saiga_linalg_last_error,LIB),Cstring,()))))
function storage(args, ninput)
    all(x -> x isa Matrix{ComplexF64} || x isa Vector{Float64},args) || throw(ArgumentError("dense complex128 matrices and real64 singular values required"))
    for i in ninput+1:length(args), j in 1:i-1
        Base.mightalias(args[i],args[j]) && throw(ArgumentError("output aliases another buffer"))
    end
end
function annotations(config,args,ninput)
    Rules.width(config)==1 || throw(ArgumentError("width one required"))
    storage(map(x->x.val,args),ninput)
    for (i,x) in enumerate(args)
        x isa Const && (i<=ninput ? continue : throw(ArgumentError("active output required")))
        x isa Dup || throw(ArgumentError("duplicated arrays required"))
        typeof(shadow(x))==typeof(x.val) && size(shadow(x))==size(x.val) || throw(DimensionMismatch("shadow shape/type"))
        any(y->Base.mightalias(shadow(x),y.val),args) && throw(ArgumentError("shadow aliases primal"))
        for y in args[1:i-1]
            y isa Const || !Base.mightalias(shadow(x),shadow(y)) || throw(ArgumentError("shadows overlap"))
        end
    end
end
function primal(::Val{1},a,b,c)
    m,k=size(a); kb,n=size(b)
    k==kb && size(c)==(m,n) || throw(DimensionMismatch("matmul"))
    out=similar(c)
    check(ccall((:saiga_zmatmul_checked,LIB),Cint,(Cint,Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid}),m,n,k,a,b,out))
    return (out,), (copy(a),copy(b))
end
function primal(::Val{2},a,q)
    m,n=size(a); size(q)==size(a) || throw(DimensionMismatch("QR"))
    out=similar(q); r=Matrix{ComplexF64}(undef,n,n)
    check(ccall((:saiga_zqr_checked,LIB),Cint,(Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid}),m,n,a,out,r))
    return (out,), (out,r)
end
function primal(::Val{3},a,u,s,vh)
    m,n=size(a); r=min(m,n)
    size(u)==(m,r) && size(s)==(r,) && size(vh)==(r,n) || throw(DimensionMismatch("SVD"))
    ou=similar(u); os=similar(s); ov=similar(vh)
    check(ccall((:saiga_zsvd_checked,LIB),Cint,(Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid}),m,n,a,ou,os,ov))
    return (ou,os,ov), (ou,os,ov)
end
function tangent(::Val{1},state,d)
    a,b=state; da,db=d; m,k=size(a); n=size(b,2); dc=zeros(ComplexF64,m,n)
    check(ccall((:saiga_zmatmul_jvp_checked,LIB),Cint,(Cint,Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid}),m,n,k,a,da,b,db,dc)); (dc,)
end
function tangent(::Val{2},state,d)
    q,r=state; m,n=size(q); dq=similar(q)
    check(ccall((:saiga_zqr_q_jvp_checked,LIB),Cint,(Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid}),m,n,q,r,d[1],dq)); (dq,)
end
function tangent(::Val{3},state,d)
    u,s,vh=state; m=size(u,1); n=size(vh,2); du=similar(u); ds=similar(s); dv=similar(vh)
    check(ccall((:saiga_zsvd_jvp_checked,LIB),Cint,(Cint,Cint,Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid}),m,n,u,s,vh,d[1],du,ds,dv)); (du,ds,dv)
end
function pullback(::Val{1},state,g)
    a,b=state; m,k=size(a); n=size(b,2); ga=similar(a); gb=similar(b)
    check(ccall((:saiga_zmatmul_vjp_checked,LIB),Cint,(Cint,Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid}),m,n,k,a,b,g[1],ga,gb)); (ga,gb)
end
function pullback(::Val{2},state,g)
    q,r=state; m,n=size(q); ga=similar(q)
    check(ccall((:saiga_zqr_q_vjp_checked,LIB),Cint,(Cint,Cint,Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cvoid}),m,n,q,r,g[1],ga)); (ga,)
end
function pullback(::Val{3},state,g)
    u,s,vh=state; m=size(u,1); n=size(vh,2); ga=zeros(ComplexF64,m,n)
    check(ccall((:saiga_zsvd_vjp_checked,LIB),Cint,(Cint,Cint,Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid},Ptr{Cvoid},Ptr{Cdouble},Ptr{Cvoid},Ptr{Cvoid}),m,n,u,s,vh,g[1],g[2],g[3],ga)); (ga,)
end
# The bindings own private factor/input snapshots; later caller mutation is safe.
for (name,op,ni,names) in ((:matmul!,1,2,(:a,:b,:c)),(:qr_q!,2,1,(:a,:q)),(:svd!,3,1,(:a,:u,:s,:vh)))
    plain=[:($n::$(n==:s ? Vector{Float64} : Matrix{ComplexF64})) for n in names]
    ann=[:($n::Enzyme.Annotation) for n in names]
    vals=Expr(:tuple,names...)
    @eval begin
        function $name($(plain...))
            args=$vals; storage(args,$ni)
            outputs,_=primal(Val($op),args...)
            foreach(copyto!,args[$ni+1:end],outputs)
            nothing
        end
        function Rules.forward(config::Rules.FwdConfig,::Const{typeof($name)},::Type{<:Const},$(ann...))
            args=$vals; annotations(config,args,$ni)
            outputs,state=primal(Val($op),map(x->x.val,args)...)
            dirs=map(x->x isa Const ? zero(x.val) : shadow(x),args[1:$ni])
            dout=tangent(Val($op),state,dirs)
            foreach((a,v,d)->(copyto!(a.val,v);copyto!(shadow(a),d)),args[$ni+1:end],outputs,dout)
            Threads.atomic_add!(counters[1],1)
            nothing
        end
        function Rules.augmented_primal(config::Rules.RevConfig,::Const{typeof($name)},::Type{<:Const},$(ann...))
            args=$vals; annotations(config,args,$ni)
            outputs,state=primal(Val($op),map(x->x.val,args)...)
            tangent(Val($op),state,map(x->zero(x.val),args[1:$ni])) # validate derivative domain before commit
            foreach((a,v)->copyto!(a.val,v),args[$ni+1:end],outputs)
            Threads.atomic_add!(counters[2],1)
            Rules.AugmentedReturn(nothing,nothing,state)
        end
        function Rules.reverse(config::Rules.RevConfig,::Const{typeof($name)},::Type{<:Const},state,$(ann...))
            args=$vals
            gradients=pullback(Val($op),state,map(shadow,args[$ni+1:end]))
            for (a,g) in zip(args[1:$ni],gradients)
                a isa Const || (shadow(a) .+= g)
            end
            foreach(a->fill!(shadow(a),0),args[$ni+1:end])
            Threads.atomic_add!(counters[3],1)
            ntuple(_->nothing,$(length(names)))
        end
    end
end
end
