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

## Partial traces and repeated-index contractions

Distinguish a one-input partial trace from a two-input bilinear contraction.
For disjoint paired axes, `y[j] = sum_k A[j,k,k]` is complex-linear:
`dy[j] = sum_k dA[j,k,k]`, while reverse adds `bar_y[j]` to every matching
diagonal component of `bar_A` and leaves off-diagonal baselines unchanged.
There is no conjugation in this linear trace map; conjugations can instead arise
from the surrounding loss or an explicitly conjugated input. Preserve free-axis
order and paired-axis extents in the actual native representation.

Its distributed forward route can merge several owned contributions into one
output. Its transpose copies that output cotangent back to all contributing
owners; it is not merely an inverse permutation. Keep logical final seeds
separate from this operation's collective adjoint. Test labelled free components,
multiple traced pairs, nonidentity physical layouts, genuinely complex data,
nonzero cotangent baselines and empty owners. A scalar norm or a trace on one
rank does not establish the general route. A binding that gathers the output
cotangent can be correct without having scalable replicated memory. These laws
are adapter guidance, not additional certified language runtimes.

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

### Distribute an existing spectral pullback

Diagnose a native factorization status before treating it as an AD failure.
With small matrices and many ranks, redundant local numerical work can select
different algorithms on empty owners and produce non-bitwise-identical replicas.
Inspect the backend's precise status definition and preserve the rejected run.
Do not simply ignore a warning or broadcast one rank's factors to conceal it.
If a declared numerical policy accepts a particular consistency warning, bound
the replica discrepancy collectively, establish one agreed spectrum, and check
input reconstruction and both factor orthogonalities before use. Test rejection
of a large replica discrepancy and of factors that reconstruct correctly but
violate orthogonality. Retain rank/gap/gauge guards: a small primal residual is
not a derivative error bound. Record this validation policy and its cost in
primal comparisons and end-to-end timings; other failure statuses remain errors.

If a rule gathers factors and repeats dense products on every rank, that work
does not shrink with rank count. The native-library policy favors expressing
those products with the application's distributed operations, while preserving
factorization, truncation, gauge and rejection domain. This policy is not evidence
of a speedup: validate the new path and compare complete time and memory,
including redistribution, before claiming an improvement. For a retained thin SVD,
the projections `Uᴴ barU_kept` and `Vᴴ barV_kept` have shape `r × k`, where
`r = min(m,n)` and `k` is the retained count. Their discarded rows carry response
across the truncation boundary; replacing them with `k × k` cores changes the
derivative. A replicated `r × k` core is an intermediate design, not universally
small or a fully memory-scalable algorithm. Preserve rectangular complements and
the imaginary diagonal response as well as off-diagonal gap terms.

For a supported phase convention expressed by weighted column anchors, compute
anchors and phase cotangents from owned entries and reduce the column scalars.
This can avoid full-factor gathering in reverse. It does not remove full-factor
replication in the primal, tangent rule or recomputation; audit those paths
separately. Keep the original anchor/rank/gap guards and owned saved factors.
Canonicalize layouts through the native tensor operations before assuming that
matching global indices have matching owners. Lazy axis metadata, physical
adjoints and regrouping into matrices are distinct operations. Empty local
owners must still enter required collectives. Restore the destination's actual
layout when accumulating; do not allreduce an already assembled partitioned
cotangent a second time.

Validate phase-dependent losses in addition to invariant application energies:
the latter can hide a missing phase pullback. Exercise separate factor seeds,
retained/discarded coupling, tall and wide matrices, nonidentity axis groupings,
nonzero baselines, saved-input mutation and repeated reverse calls. Add labelled
map tests, reordered communicators and empty owners when supported, then test
the actual AD backend composition. A manual primitive pullback probe alone does
not certify backend registration or the complete application's derivative.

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
