# Factorization and forward thermodynamic response

Read `spec/profiles/spectral-factor-response-v0.md` in the located SAIGA checkout
when AD reaches an opaque SVD or truncation, plus the relevant language binding.
This guidance does not establish a general SAIGA factorization runtime.

For randomized factorizations supplied through operator callbacks, also read
[randomized-spectral-response.md](randomized-spectral-response.md) for sample
replay, callback conjugations and complex invariant-output checks.

## Spectral domain

Inspect physical inputs, not only random full-rank fixtures. Fixed bond dimension
can retain exact null channels, where blindly differentiating sqrt(s) fails.
Establish a fixed-rank family and whether a factor-pair rule can keep null
channels zero. Small singular values alone do not establish structural zeros.
Disclose any projection threshold, inspect retained-rank stability under
perturbation, and compare original primals. A null-null tangent check is
necessary but does not prove rank stability in a neighborhood.

Distinguish retained positive degeneracy, a retained/discarded gap closure, and
degeneracy confined to discarded vectors. Include discarded-space contributions
to retained-vector response. Do not freeze vectors, clip gap denominators or add
noise to make AD run. Long renormalization iterations can develop degeneracies
even away from critical temperature. Check the entire executed path.

Use reconstruction derivatives and invariant products to test SVD rules without
confusing arbitrary sign/gauge changes with derivative errors. A scalar physical
observable alone may hide an incorrect primitive.

Name the output before declaring a degeneracy unsupported: individual vectors,
projectors, reconstructed truncated matrices and physical scalars have different
smoothness requirements. A retained degenerate cluster separated from discarded
values can admit an invariant response even when a simple-spectrum factor rule
rejects it. A tie across the cutoff can instead make the selected map nonunique.

## Comparison with existing AD

When authorized as a comparator, use the other package's existing rules in a
separate environment/process and record the loaded extensions, backend, version
and source identity. Preserve any independent implementation or no-existing-AD
baseline. Compare matched input matrices, directions, truncation and objectives;
for a real reconstructed map P, test `<W, J_P[D]> = <J_P^*[W], D>` rather than
unmatched singular-vector entries. A dense trivial-sector comparison does not
certify symmetry-reduced or complex behavior. Match physical inner-product
weights before extending to nontrivial sectors.

Keep finite differences and exact reconstruction as independent references.
For fixed-rank claims use a family such as `(X+t*dX)*(Y+t*dY)`, not merely
`A+t*D`: a tangent direction alone need not keep a straight line at fixed rank.
Capture warnings by case. Do not treat finite gradients or silent execution as
evidence of correctness at degeneracy, or promote a correct restricted
direction to a general ambient gradient. Separate common-domain agreement from
diagnostic failures, and retain MPI decomposition tests for the distributed side.

## Orthonormal compression at structural rank loss

Distinguish a derivative of the package's triangular QR factors from a response
of an invariant compression/uncompression. For `A=QR`, `Q^H Q=I`, a candidate
horizontal response is `dR=Q^H dA` and
`dQ=(I-QQ^H) dA R^+`. Check both `Q^H dQ=0` and
`dQ R+Q dR=dA` on the declared fixed-rank family. The resulting `dR` need not be
triangular. This is not a drop-in rule for losses that observe arbitrary entries
of the native Q or R, and rank-changing directions require separate treatment.

Before accepting such a boundary, establish that the actual downstream map is
invariant under `Q -> QW`, `R -> W^H R`. Test extra skew-Hermitian gauge tangents
`dQ += Q Omega`, `dR -= Omega R` in the complete observable, as well as primitive
reconstruction and fresh-primal differences. A reconstruction test alone does
not establish invariance of later truncation, finite iterations or fixed random
sketches. Retain the original primal factors and disclose any numerical rank
threshold; a pseudoinverse in the derivative does not justify changing the primal.

The reverse rule must transpose the exact declared tangent map, including its
gauge choice and fixed-rank restrictions. A conventional triangular-QR or
simple-spectrum SVD VJP is not automatically the transpose of a horizontal or
subspace JVP. Include every consumed factor output (both Q and R, or U, S and
V^H), and transpose any additional linear gauge probe too. Derive the adjoint
through matrix operations, not a coordinate sweep of the JVP. Check real-pairing
identities on admissible complex directions, nonzero output seeds, structural
rank cases and MPI layouts, then check the complete invariant observable against
fresh-primal differences. A pairing test alone establishes neither an ambient
derivative at rank loss nor physical correctness of the complete composition.

For SVD gap checks, distinguish numerical rank from relative separation of each
relevant positive pair. A small positive retained singular value may be separated
from its neighbors even when its squared gap is small relative to the largest
singular value squared. Use a scale-aware test and stable gap arithmetic, then
verify retained factors and invariant outputs. Do not remove degeneracy checks
or classify all small positive channels as exact nulls to make a trajectory pass.
These are response-design obligations, not a certification of a general QR/SVD
runtime or of any particular application's full derivative.

## Forward composition and native MPI

Few input directions can favor forward mode. State which local derivatives the
AD backend generates and which tensor actions have explicit rules. A forward
value wrapper changes the application boundary; it does not establish direct AD
of arbitrary native objects. Reverse registrations imply neither JVP nor AD2.

For a higher-order claim, execute the actual nested AD path on a smooth,
separated spectrum and a simpler tensor-only control. Name the nesting strategy:
reverse-over-reverse and forward-over-reverse can reach different unsupported
code or scalar types. Separate AD/backend failures from mathematical
nondifferentiability. A timeout during compilation is inconclusive, not proof
that the derivative is unsupported. AD1 plus finite differences can validate
an AD2 result, but cannot substitute for executing AD2.

For one replicated temperature all ranks carry the same logical direction.
Reduce partitioned trace/diagonal contributions once; do not sum final replicated
forward derivative copies. Reverse parameter-gradient assembly is different.
Check rank-consistent configurations, zero/nonunit directions, repeated calls,
empty local storage where supported and decomposition-independent results.
Record off-root ownership rather than inferring distribution from process count.

Run newly used native factorizations before blaming AD. Check integer ABI and
actual LAPACK symbol providers, including helpers inside ScaLAPACK: a library
named `liblapack.so` may use an incompatible integer width. GEMM-only success is
insufficient. Keep link-order remedies local, verify symbol resolution and do
not change system alternatives as an integration workaround.

Run native smoke tests in a standalone process as well as the hosted path:
a numerical host can preload a different symbol provider and mask an ABI error.
Require finite expected outputs and an explicit completion check, not exit status
alone; some native runtime failures terminate with a successful process status.

## Thermal evidence

Keep normalization scalars, accumulated logarithms, initial temperature dependence
and explicit final factors active. For free energy per spin, k_B=1 and other
parameters fixed, `s=-f_T`, `u=f-T*f_T`, `c=-T*f_TT`. A beta=1/T input requires
its actual chain rule; it is not a renamed temperature derivative.

Separate the same finite algorithm, an independent small-system reference and
the thermodynamic limit. Energy variance supplies independent specific heat for
a temperature-independent Hamiltonian. Finite-size/truncation differences are
not automatically AD errors. Check intensive/extensive conventions.

Label AD1 followed by finite differences as a mixed method, never AD2. Sweep
difference steps: direct second differences amplify primal noise by 1/h^2, so
smaller steps can worsen agreement. Nonfinite values must fail validation. Catch
only recognized unsupported-domain exceptions when reporting skipped cases;
do not convert arbitrary assertion or primal failures into unsupported results.

Temperature AD and TRG specific heat are not new by themselves:
[Liao et al. (2019)](https://arxiv.org/abs/1903.09650) demonstrate second-order AD
of TRG free energy, and [Sugimoto (2026)](https://arxiv.org/abs/2602.08987) studies
forward TRG response and impurity methods. A novelty claim needs a scoped
comparison. Reusable native MPI integration can be valuable without a new
derivative law. Recheck literature before making a future novelty claim.
