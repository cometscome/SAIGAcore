using Test, Enzyme, LinearAlgebra, SAIGAComplexBLAS
BLAS.set_num_threads(1)

values_for(::Type{T}, m,n,shift) where T = reshape(T[complex(sin(i+shift),cos(0.7i-shift)) for i in 1:m*n],m,n)
entry(a,t,i,j) = t=='N' ? a[i,j] : t=='T' ? a[j,i] : conj(a[j,i])
# Independent scalar reference: no BLAS and no custom-rule helper.
function reference(a,b,c,params)
    ta,tb,alpha,beta=params
    m,n=size(c); k=size(a,ta=='N' ? 2 : 1)
    out=ComplexF64[beta*c[i,j]+alpha*sum(entry(a,ta,i,l)*entry(b,tb,l,j) for l in 1:k) for i in 1:m,j in 1:n]
    return sum(abs2,out)/2
end
function finite_difference(a,b,c,params)
    arrays=map(x->ComplexF64.(x),(a,b,c))
    return map(arrays) do x
        g=zero(x);h=1e-6
        for i in eachindex(x)
            old=x[i]
            x[i]=old+h; plus=reference(arrays...,params)
            x[i]=old-h; minus=reference(arrays...,params)
            dr=(plus-minus)/(2h)
            x[i]=old+im*h; plus=reference(arrays...,params)
            x[i]=old-im*h; minus=reference(arrays...,params)
            x[i]=old
            g[i]=dr+im*(plus-minus)/(2h)
        end
        g
    end
end
function objective!(c,a,b,params)
    ta,tb,alpha,beta=params
    out=BLAS.gemm!(ta,tb,alpha,a,b,beta,c)
    s=zero(real(eltype(c)))
    for z in out # test the returned alias as well as destination mutation
        s+=abs2(z)/2
    end
    s
end
function layout(x,kind)
    kind==:matrix && return x
    if kind==:block
        parent=fill(eltype(x)(7+2im),length(x)+5)
        v=reshape(view(parent,3:2+length(x)),size(x))
    else
        parent=fill(eltype(x)(7+2im),size(x,1)+3,2size(x,2)+2)
        v=view(parent,2:1+size(x,1),2:2:2size(x,2))
    end
    v .= x
    v
end
max_error=0.0
@testset "Complex GEMM independent finite differences" begin
    for T in (ComplexF64,ComplexF32), ta in ('N','T','C'), tb in ('N','T','C'), beta in (T(0),T(.4-.3im))
        a=values_for(T,ta=='N' ? 2 : 3,ta=='N' ? 3 : 2,.2)
        b=values_for(T,tb=='N' ? 3 : 4,tb=='N' ? 4 : 3,.8)
        c=values_for(T,2,4,1.3)
        params=(ta,tb,T(.7+.2im),beta)
        fd=finite_difference(a,b,c,params)
        for selection in (:both,:a,:b,:c)
            aa,bb=copy(a),copy(b); da=fill(T(.13+.07im),size(a));db=fill(T(-.21+.11im),size(b))
            for epoch in 1:2
                cc=copy(c);dc=zero(cc)
                Enzyme.autodiff(Reverse,objective!,Active,Duplicated(cc,dc),
                    selection in (:both,:a) ? Duplicated(aa,da) : Const(aa),
                    selection in (:both,:b) ? Duplicated(bb,db) : Const(bb),Const(params))
                tol=T==ComplexF64 ? 3e-8 : 4e-5
                @test da ≈ T(.13+.07im) .+ (selection in (:both,:a) ? epoch : 0).*fd[1] atol=tol rtol=tol
                @test db ≈ T(-.21+.11im) .+ (selection in (:both,:b) ? epoch : 0).*fd[2] atol=tol rtol=tol
                @test dc ≈ fd[3] atol=tol rtol=tol
                @test aa==a && bb==b
                @test sum(abs2,cc)/2 ≈ reference(a,b,c,params) atol=tol rtol=tol
                T==ComplexF64 && (global max_error=max(max_error,maximum(abs.(dc.-fd[3]))))
            end
        end
    end
end
@testset "Borrowed layouts and runtime partial activity" begin
    for kind in (:block,:strided), runtime in (false,true), selection in (:both,:a,:b)
        a=layout(values_for(ComplexF64,3,2,.1),kind); b=layout(values_for(ComplexF64,3,4,.6),kind)
        c=layout(values_for(ComplexF64,2,4,1.1),kind)
        da=layout(fill(.13+.07im,size(a)),kind);db=layout(fill(-.21+.11im,size(b)),kind);dc=layout(zero(c),kind)
        before=map(copy,(a,b));params=('C','N',.8+.3im,.2-.4im)
        fd=finite_difference(a,b,c,params)
        mode=runtime ? Enzyme.set_runtime_activity(Reverse) : Reverse
        Enzyme.autodiff(mode,objective!,Active,Duplicated(c,dc),
            selection==:b ? Const(a) : Duplicated(a,da),selection==:a ? Const(b) : Duplicated(b,db),Const(params))
        @test da ≈ .13+.07im .+ (selection!=:b).*fd[1] atol=3e-8
        @test db ≈ -.21+.11im .+ (selection!=:a).*fd[2] atol=3e-8
        @test dc ≈ fd[3] atol=3e-8
        @test a==before[1] && b==before[2]
    end
end
println("GEMM_MAX_C_FD_ERROR=",max_error)

function overwriting_inputs!(c,a,b,params)
    BLAS.gemm!(params[1],params[2],params[3],a,b,params[4],c)
    fill!(a,0); fill!(b,0)
    s=0.0
    for z in c
        s+=abs2(z)/2
    end
    return s
end
@testset "Saved inputs survive subsequent overwrites" begin
    a=values_for(ComplexF64,2,3,.2);b=values_for(ComplexF64,3,4,.6);c=values_for(ComplexF64,2,4,.9)
    params=('N','N',.8-.2im,0.0+0im); fd=finite_difference(a,b,c,params)
    da=zero(a);db=zero(b);dc=zero(c)
    Enzyme.autodiff(Reverse,overwriting_inputs!,Active,Duplicated(c,dc),Duplicated(a,da),Duplicated(b,db),Const(params))
    @test da ≈ fd[1] atol=3e-8
    @test db ≈ fd[2] atol=3e-8
    @test all(iszero,a) && all(iszero,b) && all(iszero,dc)
end
@testset "Shared read-only input storage" begin
    p=ComplexF64[complex(sin(i),cos(.3i)) for i in 1:8];original=copy(p)
    dp=fill(.13+.07im,8)
    a=reshape(view(p,1:4),2,2);b=reshape(view(p,3:6),2,2)
    da=reshape(view(dp,1:4),2,2);db=reshape(view(dp,3:6),2,2)
    c=zeros(ComplexF64,2,2);dc=zero(c);params=('T','C',.8+.1im,0.0+0im)
    fd=finite_difference(a,b,c,params)
    expected=copy(dp);expected[1:4].+=vec(fd[1]);expected[3:6].+=vec(fd[2])
    Enzyme.autodiff(Reverse,objective!,Active,Duplicated(c,dc),Duplicated(a,da),Duplicated(b,db),Const(params))
    @test dp ≈ expected atol=3e-8
    @test p==original
    @test dp[7:8]==fill(.13+.07im,2)
end

const Rules=Enzyme.EnzymeRules
config(;runtime=false,width=1)=Rules.RevConfig{true,true,width,(false,false,false,false,true,true,false,true),runtime,false}()
function augmented(a,b,c; runtime=false,width=1,alpha=Const(.8+.2im),beta=Const(.4-.3im),ta=Const('N'))
    Rules.augmented_primal(config(;runtime,width),Const(BLAS.gemm!),Duplicated{typeof(c.val)},ta,Const('N'),alpha,a,b,beta,c)
end
@testset "Explicit boundary rejection before mutation" begin
    a=values_for(ComplexF64,2,2,.2);b=values_for(ComplexF64,2,2,.6);c=values_for(ComplexF64,2,2,.9)
    originals=map(copy,(a,b,c));da=zero(a);db=zero(b);dc=zero(c)
    @test_throws ArgumentError augmented(Duplicated(a,a),Duplicated(b,db),Duplicated(c,dc))
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Duplicated(a,dc))
    @test_throws ArgumentError augmented(Duplicated(a,c),Duplicated(b,db),Duplicated(c,dc))
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Duplicated(c,da))
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Const(c))
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Duplicated(c,dc);alpha=Active(.8+.2im))
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Duplicated(c,dc);beta=Active(.4-.3im))
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Duplicated(c,dc);width=2)
    @test_throws ArgumentError augmented(Duplicated(a,da),Duplicated(b,db),Duplicated(c,dc);ta=Const('X'))
    p=ones(ComplexF64,5);v=reshape(view(p,1:4),2,2);dv=reshape(view(p,2:5),2,2)
    @test_throws ArgumentError augmented(Duplicated(v,dv),Const(b),Duplicated(c,dc);runtime=true)
    @test (a,b,c)==originals
    @test all(iszero,da) && all(iszero,db) && all(iszero,dc)
end
@testset "Runtime-inactive borrowed input and mixed annotation" begin
    a=reshape(view(values_for(ComplexF64,6,1,.2),2:5),2,2)
    inactive_shadow=reshape(view(parent(parent(a)),2:5),2,2)
    b=values_for(ComplexF64,2,2,.6);c=values_for(ComplexF64,2,2,.9)
    original=copy(a);db=fill(-.21+.11im,size(b));dc=zero(c)
    params=('N','N',.8+.2im,.4-.3im);fd=finite_difference(a,b,c,params)
    aa=Duplicated(a,inactive_shadow);bb=Enzyme.MixedDuplicated(b,Ref(db));cc=Duplicated(c,dc)
    ret=augmented(aa,bb,cc;runtime=true)
    dc .= c # seed for sum(abs2,C)/2
    Rules.reverse(config(;runtime=true),Const(BLAS.gemm!),Duplicated{typeof(c)},ret.tape,
        Const('N'),Const('N'),Const(params[3]),aa,bb,Const(params[4]),cc)
    @test a==original
    @test db ≈ -.21+.11im .+ fd[2] atol=3e-8
    @test dc ≈ fd[3] atol=3e-8
    @test ret.primal===c && ret.shadow===dc
end

function dot_objective(x,y,weight)
    return real(weight*BLAS.dotc(x,y))
end
function dot_reference(x,y,weight)
    z=zero(ComplexF64)
    for i in eachindex(x,y)
        z+=conj(ComplexF64(x[i]))*ComplexF64(y[i])
    end
    real(weight*z)
end
function dot_fd(x,y,w)
    xx,yy=ComplexF64.(x),ComplexF64.(y)
    map((xx,yy)) do a
        g=zero(a);h=1e-6
        for i in eachindex(a)
            old=a[i];a[i]=old+h;p=dot_reference(xx,yy,w);a[i]=old-h;m=dot_reference(xx,yy,w)
            dr=(p-m)/(2h)
            a[i]=old+im*h;p=dot_reference(xx,yy,w);a[i]=old-im*h;m=dot_reference(xx,yy,w)
            a[i]=old;g[i]=dr+im*(p-m)/(2h)
        end
        g
    end
end
@testset "Complex dotc independent finite differences" begin
    for T in (ComplexF64,ComplexF32), selection in (:both,:x,:y), strided in (false,true), runtime in (false,true)
        xp=vec(values_for(T,12,1,.2));yp=vec(values_for(T,12,1,.6))
        x=strided ? view(xp,2:2:10) : copy(xp);y=strided ? view(yp,2:2:10) : copy(yp)
        dxp=fill(T(.13+.07im),12);dyp=fill(T(-.21+.11im),12)
        dx=strided ? view(dxp,2:2:10) : dxp;dy=strided ? view(dyp,2:2:10) : dyp
        before=map(copy,(xp,yp));w=T(.7+.2im);fd=dot_fd(x,y,w)
        mode=runtime ? Enzyme.set_runtime_activity(Reverse) : Reverse
        for epoch in 1:2
            Enzyme.autodiff(mode,dot_objective,Active,selection==:y ? Const(x) : Duplicated(x,dx),
                selection==:x ? Const(y) : Duplicated(y,dy),Const(w))
            tol=T==ComplexF64 ? 2e-8 : 2e-6
            @test dx ≈ T(.13+.07im) .+ (selection!=:y ? epoch : 0).*fd[1] atol=tol rtol=tol
            @test dy ≈ T(-.21+.11im) .+ (selection!=:x ? epoch : 0).*fd[2] atol=tol rtol=tol
            @test xp==before[1] && yp==before[2]
            if strided
                @test dxp[1:2:11]==fill(T(.13+.07im),6)
                @test dyp[1:2:11]==fill(T(-.21+.11im),6)
            end
        end
    end
end
function self_dot(x,w)
    real(w*BLAS.dotc(x,x))
end
function overwriting_dot(x,y,w)
    z=BLAS.dotc(x,y)
    fill!(x,0);fill!(y,0)
    real(w*z)
end
@testset "dotc aliases, saved state and rejected storage" begin
    x=vec(values_for(ComplexF64,5,1,.2));y=vec(values_for(ComplexF64,5,1,.6));w=.7+.2im
    dx=fill(.13+.07im,5);fd=dot_fd(x,x,w)
    Enzyme.autodiff(Reverse,self_dot,Active,Duplicated(x,dx),Const(w))
    @test dx ≈ .13+.07im .+ fd[1] .+ fd[2] atol=2e-8
    dx=zero(x);dy=zero(y);fd=dot_fd(x,y,w)
    Enzyme.autodiff(Reverse,overwriting_dot,Active,Duplicated(x,dx),Duplicated(y,dy),Const(w))
    @test dx ≈ fd[1] atol=2e-8
    @test dy ≈ fd[2] atol=2e-8
    @test all(iszero,x) && all(iszero,y)
    @test_throws ArgumentError Rules.augmented_primal(config(),Const(BLAS.dotc),Active{ComplexF64},Duplicated(x,x),Duplicated(y,dy))
    @test_throws ArgumentError Rules.augmented_primal(config(),Const(BLAS.dotc),Active{ComplexF64},Duplicated(x,y),Duplicated(y,dy))
    @test_throws ArgumentError Rules.augmented_primal(config(;width=2),Const(BLAS.dotc),Active{ComplexF64},Duplicated(x,dx),Duplicated(y,dy))
end
println("BITCODE_REPLACEMENT=",Enzyme.Compiler.bitcode_replacement())
