# SAIGAComplexBLAS

Optional Julia/Enzyme backend support supplied by SAIGA. Loading this package
registers first-order reverse rules for complex `LinearAlgebra.BLAS.gemm!`
and the two-vector `BLAS.dotc` in
the current Julia process. It does not load MPI or change SAIGA Core, and does
not define application-specific derivatives or replace a numerical package's source.

```julia
using Pkg
Pkg.develop(path="/path/to/SAIGA/implementations/julia-complex-blas")
using SAIGAComplexBLAS  # integration layer only
using Enzyme, LinearAlgebra
# Differentiate the ordinary application with Enzyme as usual.
```

This is an explicit opt-in companion package, not an extension automatically
loaded by `using SAIGA`. Keep application modules independent of this package.
Rules for functions owned by LinearAlgebra affect the entire process after
loading; do not combine conflicting third-party rules for the same signature.
Enzyme is pinned to 0.13.221, the tested backend. Revalidate before widening it.

## Implemented boundary

For `C_new = alpha * op(A) * op(B) + beta * C_old`, flags `N`, `T` and `C`
select identity, transpose and conjugate transpose. `alpha` and `beta` are
constant, potentially complex. With a real-valued objective, a complex
cotangent stores `dL/d(real(z)) + im*dL/d(imag(z))`. Thus, with incoming `G`,

```
bar_X += conj(alpha) * G * Y'
bar_Y += conj(alpha) * X' * G
bar_C_old = conj(beta) * G
```

Here `X=op(A)`, `Y=op(B)`. Reverse maps `bar_X` and `bar_Y` back with the
corresponding identity/transpose/adjoint. Input shadows accumulate; the
old destination shadow is cleared for `beta=0`, including when its incoming
seed contains NaN. Returning `C` aliases the same primal and shadow buffers.

The primal and both reverse products call complex BLAS GEMM. Each call tapes
owned copies of the operated inputs and allocates temporary reverse products.
Subsequent input mutation therefore cannot invalidate saved values. This is
not allocation-free reverse or a performance claim. No four-real-GEMM rewrite
is used. Enzyme may substitute its bitcode BLAS implementations under its
default preferences. The native-BLAS acceptance run explicitly disables that
substitution in the test environment's `LocalPreferences.toml`:

```toml
[Enzyme]
bitcode_replacement = "false"
```

This is an Enzyme 0.13.221 preference, not a process-global setting changed by
this package. It affects other unsupported external calls too; use a dedicated
environment and revalidate other application paths before adopting it broadly.

For `z = dotc(x,y) = sum(conj(x[i])*y[i])` and incoming complex scalar `g`,
the new rule accumulates `bar_x += conj(g)*y` and `bar_y += g*x` with ordinary
element loops. Its primal remains BLAS `dotc`, and input snapshots protect
against subsequent mutation. Read-only aliases such as `dotc(x,x)` accumulate
both contributions. This rule is needed when bitcode substitution is disabled.

Supported: CPU `ComplexF32`/`ComplexF64` strided matrices with BLAS-compatible
column layout for GEMM, strided vectors for two-argument dotc, width-one reverse,
all/partial/constant input selections,
`Duplicated`, `DuplicatedNoNeed`, and internal `MixedDuplicated` storage.
The storage shadow must have matching axes and, for GEMM, column-contiguous storage.
`Const` inputs and runtime-inactive inputs do not receive gradients. Runtime
inactivity requires exactly matching primal/shadow pointers, axes and strides;
partial overlap is rejected. Input read-only aliases may share corresponding
shadow storage. Destination/input overlap and destination/input-shadow overlap
are conservatively rejected using `Base.mightalias`, even for some disjoint
views of a common parent. Every active shadow must be disjoint from all primal
arrays. Checks run before primal mutation.

Active coefficients, batched reverse, invalid flags, and unsupported alias
patterns are rejected at the rule boundary. Vector GEMM signatures, pointer
APIs, arbitrary overlapping writes, GPU, forward mode, higher derivatives,
complex-valued final objectives, and other BLAS/LAPACK operations are outside
this package's supported slice. Application-level activity and mutation
constraints must be validated separately for the requested computation.

## Validation

`test/runtests.jl` uses independent scalar-loop references and finite
differences in every real and imaginary coordinate. It exercises all nine
flag pairs, both precisions, zero/nonzero complex beta, partial activity,
existing input-gradient baselines, repeated calls, borrowed block/strided
layouts, shared read-only storage, input overwrites after GEMM, runtime-inactive
views, internal mixed annotations, and rejection before mutation. Inner-product
tests cover a complex output weight, both precisions, nonunit strides,
self-inner-products, subsequent mutation and partial activity.

Run from an environment containing this package, Enzyme and Test:

```sh
julia --startup-file=no --threads=1 --project=/path/to/environment \
  implementations/julia-complex-blas/test/runtests.jl
```

Record executable commands, backend versions, effective BLAS preferences and
results for the environment being tested. Validate application composition
separately; these operation-level tests do not establish package-wide or MPI
support.
