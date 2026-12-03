using Enzyme, Test, LinearAlgebra
include("SAIGAMPIComplexLinalg.jl")
const SM=SAIGAMPIComplexLinalg
const LIB=SM.LIB
function loss!(meta,a,b,y)
    p,hp,ucol,cidx=meta;kind=p.info[3];r=min(p.info[4],p.info[5]);rank=p.info[1];np=p.info[2]
    u=zeros(ComplexF64,p.lengths[3]);s=zeros(p.lengths[4]);v=zeros(ComplexF64,p.lengths[5]);x=[0.0]
    SM.apply!(p,a,b,u,s,v)
    if kind==3
        for i in eachindex(u)
            j=ucol[i]+1;u[i]*=j<r ? sqrt(s[j]) : 0.0
        end
        c=zeros(ComplexF64,hp.lengths[3]);ds=zeros(1);dv=zeros(ComplexF64,1)
        SM.apply!(hp,u,v,c,ds,dv)
        for i in eachindex(c)
            k=cidx[i];x[1]+=real(conj(complex(.1+.001k,-.07+.0003k))*c[i])
        end
        for i in 1:r
            x[1]+=.03*(rank+1)/(np*(np+1)/2)*i*s[i]
        end
    else
        for i in eachindex(u)
            k=cidx[i];x[1]+=real(conj(complex(.1+.001k,-.07+.0003k))*u[i])
        end
    end
    g=[0.0];SM.sum!(p,x,g)
    z=[g[1]*(rank+1)/(np*(np+1)/2)];SM.sum!(p,z,y)
    nothing
end
function indices(p,field,m)
    n=p.lengths[field+1];i=zeros(Cint,n);j=similar(i)
    SM.check(ccall((:saiga_mpi_indices,LIB),Cint,(UInt64,Cint,Ptr{Cint},Ptr{Cint}),p.handle,field,i,j))
    i .+ m.*j,j
end
value(i,j,w)=complex(sin(.31*(i+1)+.7*(j+1)+w),cos(.51*(i+1)-.23*(j+1)+w))+(i==j ? 2*(i+1) : 0)
direction(i,j,w)=complex(sin(.27*(i+1)+.53*(j+1)+w),cos(.37*(i+1)-.17*(j+1)+w))
function reference(kind,a,b)
    m,n=size(a);r=min(m,n);extra=0.0
    if kind==1
        c=a*b
    elseif kind==2
        c=Matrix(qr(a).Q)
    elseif kind==3
        f=svd(a);c=f.U[:,1:r-1]*Diagonal(sqrt.(f.S[1:r-1]))*f.Vt[1:r-1,:]
        extra=.03sum(i*f.S[i] for i in 1:r)
    else
        c=Matrix(adjoint(a))
    end
    sum(real(conj(complex(.1+.001*(i-1),-.07+.0003*(i-1)))*c[i]) for i in eachindex(c))+extra
end
function total(p,x)
    y=[0.0];SM.sum!(p,[x],y);y[1]
end
function main()
    SM.check(ccall((:saiga_mpi_init,LIB),Cint,()))
    cf=ccall((:saiga_mpi_world,LIB),Cint,());np=parse(Int,ENV["OMPI_COMM_WORLD_SIZE"]);nr=np==4 ? 2 : 1
    gh=ccall((:saiga_mpi_grid,LIB),UInt64,(Cint,Cint,Cint,Cint),cf,nr,np÷nr,1);gh==0 && SM.check(1)
    checks=0;maxerr=0.0;values=Float64[];rank=0
    @testset "MPI Julia actual Enzyme" begin
    for (kind,m,n,k) in ((1,8,6,4),(2,8,4,4),(3,8,4,4),(4,8,4,4),(3,4,8,4))
        h=ccall((:saiga_mpi_plan,LIB),UInt64,(UInt64,Cint,Cint,Cint,Cint),gh,kind,m,n,k);h==0 && SM.check(1);p=SM.Plan(h);rank=p.info[1]
        hp=kind==3 ? ccall((:saiga_mpi_plan,LIB),UInt64,(UInt64,Cint,Cint,Cint,Cint),gh,1,m,n,min(m,n)) : h
        pp=SM.Plan(hp)
        ai,_=indices(p,0,m);bi=kind==1 ? indices(p,1,k)[1] : [0]
        om=kind==4 ? n : m;ci=kind==3 ? indices(pp,2,m)[1] : indices(p,2,om)[1];_,ucol=indices(p,2,om)
        a0=[value(i,j,0) for i=0:m-1,j=0:(kind==1 ? k : n)-1];b0=[value(i,j,1) for i=0:k-1,j=0:n-1]
        a=vec(a0)[ai.+1];b=kind==1 ? vec(b0)[bi.+1] : zeros(ComplexF64,1)
        da=[direction(i%m,i÷m,0) for i in ai];db=kind==1 ? [direction(i%k,i÷k,1) for i in bi] : zero(b)
        if kind==1
            bad_a=rank==np-1 ? a[1:end-1] : a
            @test_throws ArgumentError SM.apply!(p,bad_a,b,zeros(ComplexF64,p.lengths[3]),zeros(p.lengths[4]),zeros(ComplexF64,p.lengths[5]))
        end
        meta=(p,pp,ucol,ci);y=[0.0];dy=[0.0];loss!(meta,a,b,y)
        @test y[1]≈reference(kind,a0,b0) atol=3e-11
        push!(values,y[1]);ac=copy(a);bc=copy(b);seed=-1.3;base=.17-.09im
        ga=fill(base,size(a));gb=fill(base,size(b));dy[1]=rank==np-1 ? seed : 0.0
        autodiff(Reverse,loss!,Const,Const(meta),Duplicated(a,ga),Duplicated(b,gb),Duplicated(y,dy))
        @test dy[1]==0;gA=ga.-base;gB=gb.-base
        autodiff(Forward,loss!,Const,Const(meta),Duplicated(a,da),Duplicated(b,db),Duplicated(y,dy))
        push!(values,dy[1]);@test seed*dy[1]≈total(p,real(dot(gA,da)+dot(gB,db))) atol=3e-10
        for field in 1:(kind==1 ? 2 : 1)
            x,ids,grad,original,ng=field==1 ? (a,ai,gA,ac,length(a0)) : (b,bi,gB,bc,length(b0))
            for coord in 0:ng-1,phase in (1.0,1.0im)
                loc=findfirst(==(coord),ids);step=2e-6
                isnothing(loc) || (x[loc]+=step*phase);loss!(meta,a,b,y);yp=y[1]
                isnothing(loc) || (x[loc]-=2step*phase);loss!(meta,a,b,y);ym=y[1]
                isnothing(loc) || (x[loc]=original[loc])
                actual=total(p,isnothing(loc) ? 0.0 : real(conj(grad[loc])*phase));fd=seed*(yp-ym)/(2step)
                @test actual≈fd atol=4e-7
                maxerr=max(maxerr,abs(actual-fd));checks+=1
            end
        end
        dy[1]=rank==np-1 ? seed : 0.0
        autodiff(Reverse,loss!,Const,Const(meta),Duplicated(a,ga),Duplicated(b,gb),Duplicated(y,dy))
        @test ga≈base.+2gA atol=2e-11;@test gb≈base.+2gB atol=2e-11
        fill!(ga,0);dy[1]=rank==np-1 ? seed : 0.0
        autodiff(Reverse,loss!,Const,Const(meta),Duplicated(a,ga),Const(b),Duplicated(y,dy));@test ga≈gA atol=2e-11
        fill!(gb,0);dy[1]=rank==np-1 ? seed : 0.0
        autodiff(Reverse,loss!,Const,Const(meta),Const(a),Duplicated(b,gb),Duplicated(y,dy));@test gb≈gB atol=2e-11
        @test a==ac && b==bc
        autodiff(Forward,loss!,Const,Const(meta),Duplicated(a,zero(a)),Duplicated(b,zero(b)),Duplicated(y,dy));@test dy[1]≈0 atol=1e-13
        kind==3 && SM.check(ccall((:saiga_mpi_close_plan,LIB),Cint,(UInt64,),hp));SM.check(ccall((:saiga_mpi_close_plan,LIB),Cint,(UInt64,),h))
    end
    end
    SM.check(ccall((:saiga_mpi_close_grid,LIB),Cint,(UInt64,),gh))
    if rank==0
        println("ranks $np coordinates $checks max_fd $maxerr")
        println("values ",values)
        println("Julia ",VERSION," Enzyme ",pkgversion(Enzyme))
        println("MPI_JULIA_PASS")
    end
    SM.check(ccall((:saiga_mpi_finalize,LIB),Cint,()))
end
main()
