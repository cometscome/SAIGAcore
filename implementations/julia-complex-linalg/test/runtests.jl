using Enzyme, Test, Random
using LinearAlgebra: dot, qr, Diagonal, svdvals, I
include(joinpath(@__DIR__,"../src/SAIGAComplexLinalg.jl"))
using .SAIGAComplexLinalg
const SL=SAIGAComplexLinalg
function loss(op,a,b,seed)
    m,n=size(a); r=min(m,n); y=0.0
    if op==0
        c=zeros(ComplexF64,m,m); matmul!(a,b,c)
        for i in eachindex(c)
            y+=real(conj(complex(.1+.013*(i-1),-.07+.009*(i-1)))*c[i])
        end
    elseif op==1
        q=zero(a); qr_q!(a,q)
        for i in eachindex(q)
            y+=real(conj(complex(.1+.013*(i-1),-.07+.009*(i-1)))*q[i])
        end
    else
        u=zeros(ComplexF64,m,r); s=zeros(r); vh=zeros(ComplexF64,r,n)
        if op==3
            q=zero(a); qr_q!(a,q); qh=zeros(ComplexF64,n,m)
            for j in 1:m, i in 1:n
                qh[i,j]=conj(q[j,i])
            end
            c=zeros(ComplexF64,n,n); matmul!(qh,a,c)
            ub=zeros(ComplexF64,n,n); svd!(c,ub,s,vh)
            matmul!(q,ub,u)
        else
            svd!(a,u,s,vh)
        end
        k=max(1,r-1)
        for j in 1:n, i in 1:m
            x=0.0+0.0im
            for t in 1:k
                x+=u[i,t]*sqrt(s[t])*vh[t,j]
            end
            y+=real(conj(complex(.1+.013*(i-1+m*(j-1)),-.07+.009*(i-1+m*(j-1))))*x)
        end
    end
    seed*y
end
function main()
    Random.seed!(718); maxerr=0.0; checks=0
    @testset "actual Enzyme forward and reverse" begin
        for (op,m,n) in ((0,5,3),(1,5,3),(2,5,3),(2,3,5),(3,5,3))
            a=randn(ComplexF64,m,n); b=randn(ComplexF64,n,m)
            for i=1:min(m,n); a[i,i]+=2i; end
            da=randn(ComplexF64,m,n); db=randn(ComplexF64,n,m)
            seed=-1.3; baseline=.17-.09im
            ga=fill(baseline,size(a)); gb=fill(baseline,size(b)); ac=copy(a); bc=copy(b)
            autodiff(Reverse,loss,Active,Const(op),Duplicated(a,ga),Duplicated(b,gb),Const(seed))
            ga0=ga.-baseline; gb0=gb.-baseline
            dy=autodiff(Forward,loss,Duplicated,Const(op),Duplicated(a,da),Duplicated(b,db),Const(seed))[1]
            @test dy≈real(dot(ga0,da)+dot(gb0,db)) atol=2e-10
            for (arr,g) in ((a,ga0),(b,gb0)), i in eachindex(arr), d in (1.0,1.0im)
                x=arr[i]; h=1e-6
                arr[i]=x+h*d; yp=loss(op,a,b,seed)
                arr[i]=x-h*d; ym=loss(op,a,b,seed); arr[i]=x
                fd=(yp-ym)/(2h); actual=real(conj(g[i])*d)
                maxerr=max(maxerr,abs(fd-actual)); checks+=1
                @test actual≈fd atol=3e-8
            end
            autodiff(Reverse,loss,Active,Const(op),Duplicated(a,ga),Duplicated(b,gb),Const(seed))
            @test ga≈baseline.+2ga0 atol=2e-11
            @test gb≈baseline.+2gb0 atol=2e-11
            fill!(ga,0)
            autodiff(Reverse,loss,Active,Const(op),Duplicated(a,ga),Const(b),Const(seed))
            @test ga≈ga0 atol=2e-11
            fill!(gb,0)
            autodiff(Reverse,loss,Active,Const(op),Const(a),Duplicated(b,gb),Const(seed))
            @test gb≈gb0 atol=2e-11
            dy=autodiff(Forward,loss,Duplicated,Const(op),Duplicated(a,da),Const(b),Const(seed))[1]
            @test dy≈real(dot(ga0,da)) atol=2e-10
            @test a==ac && b==bc
            @test autodiff(Forward,loss,Duplicated,Const(op),Duplicated(a,zero(a)),Duplicated(b,zero(b)),Const(seed))[1]≈0 atol=1e-13
        end
    end
    @testset "primal references and mutation contract" begin
        a=randn(ComplexF64,5,3); b=randn(ComplexF64,3,2); c=zeros(ComplexF64,5,2)
        matmul!(a,b,c); @test c≈a*b
        q=zero(a); qr_q!(a,q); @test q≈Matrix(qr(a).Q)
        u=similar(a); s=zeros(3); vh=zeros(ComplexF64,3,3); svd!(a,u,s,vh)
        @test u*Diagonal(s)*vh≈a; @test s≈svdvals(a)
        # Direct split-rule tests supplement (do not replace) real autodiff above.
        for op in 1:3
            av=copy(a); bv=copy(b)
            outs,state = op==1 ? SL.primal(Val(1),av,bv,c) : op==2 ? SL.primal(Val(2),av,q) : SL.primal(Val(3),av,u,s,vh)
            ins=op==1 ? (av,bv) : (av,)
            f=op==1 ? matmul! : op==2 ? qr_q! : svd!
            cfg=SL.Rules.RevConfig{false,false,1,ntuple(_->true,1+length(ins)+length(outs)),false,false}()
            args=(map(x->Duplicated(x,fill(.13-.08im,size(x))),ins)...,map(x->Duplicated(copy(x),zero(x)),outs)...)
            aug=SL.Rules.augmented_primal(cfg,Const(f),Const{Nothing},args...)
            # Gauge-invariant singular-value objective; arbitrary QR/product seeds.
            seeds=op==3 ? (zero(outs[1]),ones(3),zero(outs[3])) : map(x->randn(ComplexF64,size(x)),outs)
            expected=SL.pullback(Val(op),state,seeds)
            for (x,g) in zip(args[length(ins)+1:end],seeds); copyto!(SL.shadow(x),g); end
            for x in args; fill!(x.val,77); end
            SL.Rules.reverse(cfg,Const(f),Const{Nothing},aug.tape,args...)
            for (x,g) in zip(args,expected); @test SL.shadow(x)≈(.13-.08im).+g; end
            @test all(x->all(iszero,SL.shadow(x)),args[length(ins)+1:end])
        end
    end
    @testset "reject before mutation" begin
        a=randn(ComplexF64,3,3); q=fill(7.0+0im,3,3); dq=zero(q)
        cfg=SL.Rules.FwdConfig{false,false,1,false,false}()
        @test_throws ArgumentError qr_q!(a,a)
        @test_throws ArgumentError SL.Rules.forward(cfg,Const(qr_q!),Const{Nothing},Duplicated(a,a),Duplicated(q,dq))
        @test all(==(7),q)
        bad=zeros(ComplexF64,3,3)
        @test_throws ArgumentError SL.Rules.forward(cfg,Const(qr_q!),Const{Nothing},Duplicated(bad,zero(bad)),Duplicated(q,dq))
        @test all(==(7),q)
        u=copy(q); s=fill(7.0,3); vh=copy(q)
        tied=Matrix{ComplexF64}(I,3,3)
        @test_throws ArgumentError SL.Rules.forward(cfg,Const(svd!),Const{Nothing},Duplicated(tied,zero(tied)),Duplicated(u,zero(u)),Duplicated(s,zero(s)),Duplicated(vh,zero(vh)))
        @test all(==(7),u) && all(==(7),s) && all(==(7),vh)
    end
    @test all(>(0),SL.rule_counts())
    println("coordinate_checks $checks max_fd_error $maxerr")
    println("rule_counts ",SL.rule_counts())
    println("Julia ",VERSION," Enzyme ",pkgversion(Enzyme))
    println("JULIA_PASS")
end
main()
