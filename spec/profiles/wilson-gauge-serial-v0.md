# Serial Wilson gauge-action profile

Status: bounded experimental local-AD profile, with a tested Fortran/Enzyme
binding. No MPI conformance is claimed.

## Mathematical map

On a periodic four-dimensional lattice, each owned link `U_mu(x)` is a 3x3
complex matrix. Define

```text
P_mu,nu(x) = U_mu(x) U_nu(x+mu) U_mu(x+nu)^dagger U_nu(x)^dagger
S(U; beta) = beta * sum_(x,mu<nu) [1 - ReTr(P_mu,nu(x))/3].
```

`beta=1.9` is fixed in this profile. Geometry and index maps stay fixed through
reverse. All real and imaginary link components are requested inputs. The
ambient polynomial extension is tested on general complex matrices as well as
SU(3) links; an off-manifold value of S need not be positive.

For real S, use `bar_U = dS/dRe(U) + i*dS/dIm(U)` and
`dS = Re sum(conj(bar_U) * delta_U)` componentwise. For a Hermitian traceless H,
the left SU(3) tangent test uses `U(epsilon)=exp(i*epsilon*H) U` and pairs the
ambient cotangent with `i H U`. This fixes the sign and convention without
asserting equality to an HMC force with a different generator normalization.

## Requirements

| ID | Obligation |
|---|---|
| G-PRIMAL | Delegate to the selected application's original gauge computation; record all source changes and compare with an independent periodic-loop reference. |
| G-ACTIVITY | Differentiate all requested complex components. Keep beta and structural metadata constant; retain active intermediate workspace shadows. |
| G-MUTATION | Preserve owned input links; define halo refresh as overwrite. Returned scalar has one unit reverse seed; default output-ghost seeds are zero. |
| G-HALO-MAP | Every halo component comes from independently specified modulo-wrapped owned coordinates, including every corner consumed or claimed valid. |
| G-HALO-ADJOINT | Under the real complex inner product, all halo contributions add to owners and old overwritten-ghost sensitivity vanishes. Test this independently of G-HALO-MAP. |
| G-COMPOSE | Compare the full action gradient with central finite differences of each owned real/imaginary component, including periodic seams. |
| G-REFERENCE | Compare whole-field directions and SU(3)-preserving tangent directions with an independent modulo-indexed action. |
| G-ACCUMULATE | Two repeated reverse calls with a completed owned baseline give `baseline + 2*gradient`; work/ghost initialization must not erase that baseline. |
| G-REPRESENTATION | Preserve numerical/metadata roles through ABI/lowering; fail rather than discard activity when the backend cannot represent them. |

These obligations reuse `010`, `050` and `070`. They do not prescribe a record
layout, Enzyme metadata, compiler flags, a new execution IR or hand-written
local derivatives.

## Reproducible acceptance fixture

The [fixture source](../../examples/ltk-fortran-enzyme/test_ltk.f90) fixes two
deterministic inputs, not compiler-specific random streams:

1. Identity plus small sine/cosine complex perturbations of every entry.
2. Products of two real plane rotations and a diagonal unitary phase with
   determinant one; both unitarity and determinant are checked.

Run both on `4x4x4x4` and `2x4x2x4`. Poison initial ghost entries before AD.
Use a separate labelled field for routing, independent sine/cosine weights for
the halo transpose, and nonzero owned baselines for repeated reverse execution.
The executable source supplies all formula coefficients and iteration orders.

The independent action uses intrinsic matrix multiplication and explicit
modulo indices, never the application's wing, shift, staple or measurement
functions. The differentiated action must still call the application code;
rewriting it to match the reference does not satisfy G-PRIMAL.

Acceptance thresholds used by the fixture:

- Primal action: `abs(S-Sref)/(1+abs(Sref)) <= 2e-12`.
- Labelled halo map: exact equality. Halo-transpose max absolute error `<=2e-13`;
  real inner-product scaled error `<=2e-12`.
- Old ghost cotangents: max absolute value `<=1e-12`.
- Owned primal and primal metadata: unchanged, exact comparison.
- Every coordinate, centered step `1e-4`:
  `abs(AD-FD)/(1+abs(AD)) <= 2e-7`.
- Repeated baseline accumulation: max absolute error `<=2e-11`.
- Independent whole-field and SU(3) tangent differences at steps `1e-3`, `1e-4`,
  `1e-5`: scaled error `<=2e-6`, with the observed step dependence reported.
  SU(3) tangents use diagonal and off-diagonal generators at one boundary link;
  this is not an exhaustive test of all eight generators at every link.

For `4^4` there are 18,432 real coordinates per field; for `2x4x2x4` there are
4,608. Other geometries require their own evidence. Finite-difference roundoff
and truncation errors need not decrease monotonically at the smallest step.

## Boundary of the claim

The initial implementation is serial, isotropic, Wilson plaquettes only,
width-one periodic halos (`NBUSH=1`, `NDW=1` in LTK). There is no fermion/clover
term, rectangle action, force integrator, stochastic trajectory derivative,
active beta, MPI reduction, GPU or higher derivative in this acceptance test.
Local corner-halo success does not extend the existing Julia MPI face contract.
The [Fortran binding](../bindings/fortran-enzyme.md) records the compiler-specific
type-restoration workaround; it is not part of the mathematical profile.
