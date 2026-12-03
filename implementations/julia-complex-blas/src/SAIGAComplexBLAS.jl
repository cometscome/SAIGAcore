module SAIGAComplexBLAS

using Enzyme, LinearAlgebra
const Rules = Enzyme.EnzymeRules
const ComplexBLAS = Union{ComplexF32,ComplexF64}
const MatrixArg = Enzyme.Annotation{<:AbstractMatrix{<:ComplexBLAS}}
const VectorArg = Enzyme.Annotation{<:AbstractVector{<:ComplexBLAS}}
const Dup = Union{Enzyme.Duplicated,Enzyme.DuplicatedNoNeed,Enzyme.MixedDuplicated}

shadow(x::Union{Enzyme.Duplicated,Enzyme.DuplicatedNoNeed}) = x.dval
shadow(x::Enzyme.MixedDuplicated) = x.dval[]

function active_storage(config, x)
    x isa Enzyme.Const && return false
    x isa Dup || throw(ArgumentError("SAIGAComplexBLAS supports width-one duplicated arrays only"))
    dx = shadow(x)
    dx isa StridedArray || throw(ArgumentError("SAIGAComplexBLAS requires CPU strided shadows"))
    axes(dx) == axes(x.val) || throw(DimensionMismatch("primal/shadow axes differ"))
    if Base.mightalias(x.val, dx)
        # Immutable view wrappers can differ while describing identical storage.
        same = pointer(x.val) == pointer(dx) && strides(x.val) == strides(dx)
        Rules.runtime_activity(config) && same && return false
        throw(ArgumentError("SAIGAComplexBLAS requires disjoint primal/shadow storage"))
    end
    return true
end

op(x, t) = t == 'N' ? x : t == 'T' ? transpose(x) : adjoint(x)

function Rules.augmented_primal(config::Rules.RevConfig,
    ::Enzyme.Const{typeof(BLAS.gemm!)}, ::Type{RT},
    ta::Enzyme.Const, tb::Enzyme.Const, alpha::Enzyme.Annotation,
    a::MatrixArg, b::MatrixArg, beta::Enzyme.Annotation, c::MatrixArg,
) where {RT}
    Rules.width(config) == 1 || throw(ArgumentError("SAIGAComplexBLAS requires reverse width 1"))
    alpha isa Enzyme.Const && beta isa Enzyme.Const ||
        throw(ArgumentError("SAIGAComplexBLAS currently requires constant alpha and beta"))
    ta.val in ('N','T','C') && tb.val in ('N','T','C') ||
        throw(ArgumentError("SAIGAComplexBLAS supports N/T/C GEMM flags"))
    all(x -> x isa StridedMatrix, (a.val,b.val,c.val)) ||
        throw(ArgumentError("SAIGAComplexBLAS requires CPU strided matrices"))
    Base.mightalias(c.val,a.val) || Base.mightalias(c.val,b.val) ?
        throw(ArgumentError("GEMM destination must not alias either input")) : nothing
    activity = map(x -> active_storage(config,x), (a,b,c))
    for (x,active) in zip((a,b,c),activity)
        active || continue
        stride(shadow(x),1) == 1 ||
            throw(ArgumentError("GEMM shadows must have contiguous columns"))
        all(p -> !Base.mightalias(shadow(x),p.val), (a,b,c)) ||
            throw(ArgumentError("a GEMM shadow aliases primal storage"))
    end
    if activity[3]
        for (x,active) in zip((a,b),activity[1:2])
            active && Base.mightalias(shadow(c),shadow(x)) &&
                throw(ArgumentError("GEMM destination shadow must not alias input shadows"))
        end
    elseif activity[1] || activity[2]
        throw(ArgumentError("active GEMM inputs require an active destination workspace"))
    end
    # Own snapshots: later mutation of either input cannot invalidate reverse.
    tape = (Matrix(op(a.val,ta.val)), Matrix(op(b.val,tb.val)), activity)
    value = BLAS.gemm!(ta.val,tb.val,alpha.val,a.val,b.val,beta.val,c.val)
    primal = Rules.needs_primal(config) ? value : nothing
    deriv = Rules.needs_shadow(config) ? (activity[3] ? shadow(c) : c.val) : nothing
    return Rules.AugmentedReturn(primal,deriv,tape)
end

function Rules.reverse(config::Rules.RevConfig,
    ::Enzyme.Const{typeof(BLAS.gemm!)}, ::Type{RT}, tape,
    ta::Enzyme.Const, tb::Enzyme.Const, alpha::Enzyme.Annotation,
    a::MatrixArg, b::MatrixArg, beta::Enzyme.Annotation, c::MatrixArg,
) where {RT}
    x,y,activity = tape
    if activity[3]
        g = shadow(c)
        if !iszero(alpha.val)
            T = eltype(c.val)
            if activity[1]
                dx = Matrix{T}(undef,size(x))
                BLAS.gemm!('N','C',T(conj(alpha.val)),g,y,zero(T),dx)
                shadow(a) .+= op(dx,ta.val)
            end
            if activity[2]
                dy = Matrix{T}(undef,size(y))
                BLAS.gemm!('C','N',T(conj(alpha.val)),x,g,zero(T),dy)
                shadow(b) .+= op(dy,tb.val)
            end
        end
        # Overwrite must clear, even when the incoming cotangent contains NaN.
        iszero(beta.val) ? fill!(g,zero(eltype(g))) : (g .*= conj(beta.val))
    end
    return (nothing,nothing,nothing,nothing,nothing,nothing,nothing)
end

function Rules.augmented_primal(config::Rules.RevConfig,
    ::Enzyme.Const{typeof(BLAS.dotc)}, ::Type{RT}, x::VectorArg,y::VectorArg,
) where {RT}
    Rules.width(config) == 1 || throw(ArgumentError("SAIGAComplexBLAS requires reverse width 1"))
    x.val isa StridedVector && y.val isa StridedVector ||
        throw(ArgumentError("SAIGAComplexBLAS dotc requires CPU strided vectors"))
    activity=map(z->active_storage(config,z),(x,y))
    for (z,active) in zip((x,y),activity)
        active || continue
        all(p->!Base.mightalias(shadow(z),p.val),(x,y)) ||
            throw(ArgumentError("a dotc shadow aliases primal storage"))
    end
    tape=(copy(x.val),copy(y.val),activity)
    value=BLAS.dotc(x.val,y.val)
    return Rules.AugmentedReturn(Rules.needs_primal(config) ? value : nothing,nothing,tape)
end

function Rules.reverse(config::Rules.RevConfig,
    ::Enzyme.Const{typeof(BLAS.dotc)}, seed, tape, x::VectorArg,y::VectorArg,
)
    if seed isa Enzyme.Active
        xv,yv,activity=tape
        g=seed.val
        if activity[1]
            dx=shadow(x)
            for i in eachindex(dx,yv)
                dx[i] += conj(g)*yv[i]
            end
        end
        if activity[2]
            dy=shadow(y)
            for i in eachindex(dy,xv)
                dy[i] += g*xv[i]
            end
        end
    elseif !(seed isa Type{<:Enzyme.Const})
        throw(ArgumentError("SAIGAComplexBLAS dotc requires an Active scalar return"))
    end
    return (nothing,nothing)
end

end
