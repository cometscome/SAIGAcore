# Reusable complex primitive AD

For complex contraction, QR or SVD work, read
`implementations/complex-linalg/README.md` in the located SAIGA checkout. It is the
supported implementation contract, with executable C++, Julia and Fortran tests.
The optional companion owns explicit first-order JVP/VJP laws and registrations
for its own boundaries. It does not make arbitrary package methods or external
object layouts differentiable merely by installing this skill. Prefer the
existing Julia complex BLAS companion when the actual boundary is a supported
native BLAS method; the new companion has a different, compact-buffer scope.

## Decide what can be reused

Separate the mathematical operation from its adapter: dimensions, contraction
axes, transpose versus adjoint, compactness, native integer ABI and mutation are
adapter obligations. An arbitrary tensor contraction can use the product rule
only after its axes/packing are established. A bilinear callback's JVP alone is
not its VJP; reverse needs the corresponding adjoint contractions. For a product,
`barA += barC Bᴴ` and `barB += Aᴴ barC` under the real-loss pairing below.
Do not transfer an application's layout convention into the generic rule.

The common implementation currently supports complex128 compact CPU buffers,
Q-only thin QR, and positive simple-spectrum thin SVD. Confirm the README's
rank/gap/gauge policy against the requested map. Full QR including R, clusters,
zero singular values and arbitrary raw singular-vector phases need different or
additional rules. An invariant observable can remain differentiable where this
bounded rule rejects a factorization. Never describe rejection by a particular
rule as proof that every invariant map is nondifferentiable.

Use `g = dL/dRe(z) + i*dL/dIm(z)` and
`dL = Re(sum(conj(g)*dz))` consistently across languages. Include complex
conjugations, imaginary diagonal SVD response and rectangular complements.
Preserve the application's primal factorization where its factors satisfy the
shared gauge/domain; the C++ mathematical functions can accept external factors.
If the actual primitive backend changes, compare primal outputs explicitly.

## Reverse is a separate acceptance criterion

Register augmented forward and reverse, not only a tangent function. Save owned
inputs/factors before later mutation; add input-gradient contributions to existing
baselines and consume shadows of overwritten outputs. State tape allocation and
lifetime costs. A coordinate sweep of JVPs is a valid gradient oracle but must not
be reported as reverse Enzyme execution. Reject unsupported activity/alias cases
before writes where the API promises recoverable errors.

For each language, differentiate an ordinary loss using the backend. Verify rule
invocations and independent real/imaginary finite differences, JVP/VJP duality,
nonunit seeds, repeated accumulation, constant inputs, saved-state mutation and
output-seed consumption. Exercise tall and wide SVD, phase response, zero tangent,
rank/gap rejection and output preservation on rejected calls. Test composed
operations as well as isolated primitives. Shared mathematical kernels reduce
formula duplication but do not remove language ABI/activity tests.

C++/Fortran LLVM registration signatures are versioned backend behavior. Verify
integer slots, static-constant pointer adaptation and active buffer separation.
Equal primal/shadow pointers can represent a static Const argument in the tested
custom ABI, so the raw binding cannot also diagnose an incorrectly aliased active
input. Caller-side active-storage validation remains required. Julia has explicit
annotations and can reject that ambiguity before entering the C API.

A successful callback derivative can still mutate supposedly constant captures.
Test preservation explicitly. The recorded LLVM/Enzyme fixture required exposing
small callback bodies by inlining to avoid mixed-pointer capture activity errors.
Treat that as scoped evidence, not a universal optimization setting. Retain the
failing reproducer and verify the intended derivative after any workaround.

For matrix-free RSVD, also read
[randomized-spectral-response.md](randomized-spectral-response.md). Hold the
actual sketch fixed, differentiate both operator captures and the sampled basis,
and test the adjoint action. Scalar-loop or primitive composition around the
factor rules belongs to Enzyme; distributed semantics, arbitrary package objects,
GPU execution and second derivatives require their own conformance evidence.

## Distributed primitive composition

For a different parallelization, use [MPI portability](mpi-portability.md) to
decide which mathematical rules survive and which ownership/communication
adapters need implementation and tests.

For MPI, inspect `implementations/mpi-complex-linalg/README.md` and its tests.
It provides opt-in block-cyclic complex128 product, Q-only QR, thin SVD, physical
adjoint and scalar-sum boundaries for C++/Julia/Fortran. A serial rule plus MPI
launch does not establish distributed factorization support; trace the actual
native kernels, descriptors and owner map. Package storage still needs an adapter.

Treat partitioned matrix cotangents and replicated factor outputs differently.
Replicated singular-value seeds must collect every rank's use; partitioned input
baselines must not be summed again. Logical final-output seeding belongs to the
driver, not an altered Allreduce pullback. Test intermediate rank-dependent uses,
nonunit seeds, actual remote movement and reordered communicators.

Retain distributed descriptors/communicators and owned nonlinear state until
reverse completes. Coordinate shape/domain/activity preflight before collective
arithmetic. State which errors are collective and which remain caller obligations.
Report replicated small-factor cores and tape memory: distributed input storage
alone does not imply scalable memory, especially when the factor core is large.

For a genuinely fixed sample, an explicitly prepared frozen RHS is a legitimate
operation boundary; retain and replay the exact numerical sample. This changes
which inputs the API differentiates. Do not freeze requested operator captures
or silently replace requested Const activity with active inputs. Verify forward
and reverse activity separately: LLVM custom reverse adaptation does not certify
arbitrary Const pointers in a forward registration. Check the current binding.

If a Fortran opaque boundary loses the type of an integer handle loaded from
mixed metadata, annotate only the established integer scalar. Preserve numerical
activity and pointer fields. A successful build after annotation still requires
actual language-specific Enzyme and MPI numerical tests.
