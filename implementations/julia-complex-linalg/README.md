# SAIGAComplexLinalg (optional Julia binding)

Registers width-one forward, augmented-forward and reverse EnzymeRules for its
own `matmul!(A,B,C)`, `qr_q!(A,Q)` and `svd!(A,U,s,Vh)` functions. Each returns
`nothing` and overwrites outputs. Use qualified names to avoid the LinearAlgebra
`svd!` name collision. Inputs are dense `Matrix{ComplexF64}`, with `Vector{Float64}`
singular values; input annotations may be Const or duplicated and outputs must
have active disjoint shadows. Tested Enzyme 0.13.221, Julia 1.12.6.

Read the [shared contract](../complex-linalg/README.md) for shapes, phase gauge,
domain, real-loss cotangent convention and lifetime/alias rules. Primal/factor
snapshots and work buffers are allocated. These wrappers do not intercept
`LinearAlgebra.qr`, `LinearAlgebra.svd` or arbitrary native library calls.

Build `../complex-linalg/build.sh`, then add this local project with `Pkg.develop`
in the application's own environment and instantiate compatible dependencies.
Do not modify global environments/preferences. The shared library defaults to
`../complex-linalg/build/libsaiga_complex_linalg.so`; set
`SAIGA_COMPLEX_LINALG_LIBRARY` **before loading** to use another compatible build.

```julia
using Enzyme, SAIGAComplexLinalg
function objective(a)
    q = zero(a)
    SAIGAComplexLinalg.qr_q!(a, q)
    return real(q[1]) + 0.3imag(q[2])
end
a = ComplexF64[2+im 1; 1 3-im; 0.2im 1]
g = zero(a)
autodiff(Reverse, objective, Active, Duplicated(a,g))
```

From the repository root run `bash implementations/julia-complex-linalg/test.sh`.
The script uses the pinned validation environment by default (instantiate first),
or an already prepared `SAIGA_JULIA_PROJECT`. `JULIA_DEPOT_PATH` may select an
isolated dependency cache. [Tests](test/runtests.jl) execute actual autodiff of
ordinary losses, and separately exercise saved-state mutation and rejection.
[Results](results/test.txt) include versions, coordinate counts and rule counters.
