# Real spectral factor response

Status: language-independent first-order JVP contract for a bounded SVD split.
This document adds no general factorization runtime. Bindings must identify
their supported shapes, backend and dated executable evidence independently.

## Map and first-order action

For a real square matrix A = U diag(s) V^T, define retained factors
L = U[:, :k] sqrt(s[:k]) and R = sqrt(s[:k]) V[:, :k]^T.
Differentiate the retained vectors as well as singular values. Fixed k alone
does not imply differentiability. In this simple-spectrum rule every retained
positive value is separated from all other positive values, including discarded
ones. Discarded-only degeneracy need not invalidate a separated retained space.
A subspace/gauge-invariant rule needs its own contract and validation.

Name the differentiated output: individual factors, a spectral projector,
the reconstructed truncated matrix, or a downstream scalar. A retained
degenerate cluster separated from the discarded space can have a smooth
projector/reconstructed matrix even though individual singular vectors have no
unique derivative. Rejection by this simple-spectrum factor binding is not a
claim that every invariant observable is nondifferentiable. A tie across the
retained/discarded boundary is a different case: rank selection can be nonunique.

For H = U^T delta_A V and retained positive index i:

```text
delta_s[i] = H[i,i]
Omega_U[j,i] = (s[i]*H[j,i] + s[j]*H[i,j]) / (s[i]^2-s[j]^2)  (j != i)
Omega_V[j,i] = (s[j]*H[j,i] + s[i]*H[i,j]) / (s[i]^2-s[j]^2)  (j != i)
Omega_U[i,i] = Omega_V[i,i] = 0
delta_U[:,i] = U Omega_U[:,i]
delta_V[:,i] = V Omega_V[:,i]
```

Differentiate square-root weights and downstream computations normally. Include
all required discarded-space contributions. These formulas use square full
bases; rectangular thin decompositions need complement terms and separate tests.

## Null spaces and thresholds

At an exactly zero retained singular value, sqrt(s) is not differentiable.
A fixed-rank factor rule may keep null factor channels identically zero.
Require a declared fixed-rank family in a neighborhood and check
U_null^T delta_A V_null = 0 to numerical accuracy. This tangent test is necessary,
not proof of constant rank nearby. This is not an arbitrary rank-changing SVD rule.

Small positive values are not automatically structural zeros. A binding that
projects numerical nulls to zero must disclose thresholds, ambiguity bands,
rank assumptions and primal perturbation. Compare complete observables with
the original package at base and perturbed parameters. Do not silently clip
gap denominators or call regularization the derivative of an unchanged map.
For strictly positive retained factors, rank changes entirely in a discarded
space do not themselves require a retained-null rank-preservation condition.

## Distributed binding and acceptance

Keep products, permutations, factorization and tangents on the declared native
backend. Replicated singular values/norms differ from gathering dense tensors.
Count owned diagonal contributions once. All ranks carry the same replicated
logical parameter direction. Do not sum copies of the final forward derivative
again; reverse parameter-cotangent assembly has different semantics. Reject
rank-varying configurations before collective schedules diverge.

Verify actual BLAS/LAPACK integer and calling ABIs, including helpers newly
reached by SVD. A successful GEMM and a library filename do not establish
LP64/ILP64 compatibility. Record runtime symbol providers and link order.

Require factor and tangent reconstruction on a supported rank stratum,
sign-invariant truncated-product differences, and full-observable differences
using fresh original primals. Cover retained nulls, discarded-only degeneracy,
unsupported positive gap closures, rank-changing retained-null directions and
nonfinite values. Distributed evidence must include off-root ownership,
multiple decompositions, reordered communicators, empty local storage where
supported, repeated execution and zero/nonunit directions.

First-order rules establish neither nested AD nor second derivatives. Separate
agreement with a finite algorithm from physical finite-size/truncation error.
Only recognized unsupported-domain errors may be reported as skipped cases;
an assertion failure or native-primal mismatch must remain a test failure.

## Comparing independent AD implementations

Use the same input, direction, retained rank, index convention and scalar
observable. For a real reconstructed map P(A) and a fixed weight W, compare
`<W, J_P(A)[D]>` from a JVP with `<J_P(A)^*[W], D>` from a VJP, using the
Frobenius inner product. Raw singular-vector entries are not comparable without
a declared sign/gauge alignment. This invariant comparison does not validate
arbitrary factor-dependent objectives.

Pin and record the comparator's actual AD extensions and factorization backend;
a dependency declaration alone does not establish that a rule was executed.
Existing AD is an additional reference, not the sole oracle: also check fresh
primals, several finite-difference steps, and exact reconstruction where possible.
For a fixed-rank derivative, perturb along an explicitly fixed-rank family;
`A + h*D` can leave the rank stratum at second order even when D is tangent.

Capture numerical warnings per case, and distinguish common supported inputs
from diagnostic-only degenerate cases. A finite gradient, or absence of a
warning, does not establish correctness at a degeneracy. Matching one restricted
direction does not establish an ambient gradient. A serial comparator validates
the numerical map; the distributed binding still needs its own MPI evidence.
Symmetry-reduced comparisons require matching block multiplicities and the
physical inner-product weights; a dense trivial-sector test establishes neither
general symmetry-sector AD nor complex cotangent conventions.

SVD differential reference: James Townsend,
[Differentiating the Singular Value Decomposition](https://j-towns.github.io/papers/svd-derivative.pdf)
(2016). Null-channel policies and distributed acceptance obligations above are
binding requirements, not implementation results from that reference.
