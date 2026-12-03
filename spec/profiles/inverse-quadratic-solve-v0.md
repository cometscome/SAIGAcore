# Inverse quadratic action: implicit first-order derivative

Status: **proposed contract**, exercised by a synthetic Fortran/Enzyme fixture
and bounded LTK Wilson–clover/HMC and CCS Clover/MPI integrations. A general
solve pullback, higher derivatives and a public runtime API are not implemented
by this profile. The CCS extension has its own activity/ownership scope below.

## Motivation and source

Nagai, Ohno and Tomiya,
[Lattice Gauge Theory via LLVM-Level Automatic Differentiation](https://arxiv.org/abs/2602.20516),
Supplement S3, equations S3.1–S3.16, derives the inverse quadratic variation
and reduces it to a Dirac bilinear. S3 explicitly excludes differentiation of
the numerical linear solver; S4 describes applying AD to the Dirac operation.
This proposal uses that mathematical boundary and adds SAIGA activity,
mutation, lifetime, accuracy and validation obligations. The paper's Julia
implementation is not evidence of working LTK/Fortran integration.

## Mathematical operation and scope

For fixed pseudofermion source phi, define

```text
A(U) = D(U)^dagger D(U)
S(U; phi) = Re(phi^dagger A(U)^(-1) phi)
A(U0) chi0 = phi
eta0 = D(U0) chi0
```

Require nonsingular D, hence Hermitian positive-definite A, a real scalar
objective, and first-order reverse. The initial U-only slice
fixes phi, operator parameters, geometry and boundary conditions. Application
types and storage remain application-owned. This is an explicit mathematical
operation, not an automatic pattern match on arbitrary solver-using code.

At U0, compute the gradient by applying AD to

```text
B(U; eta0, chi0) = -2 Re(eta0^dagger D(U) chi0)
```

with both saved vectors held fixed. The implicit inverse identity supplies
this boundary rule; Enzyme differentiates the actual operator implementation.
This is a supplied mathematical derivative rule for the inverse quadratic
operation, not differentiation of CG iterations and not a hand-coded Dirac
force. B's value is -2 S at an exact solution, **not** the physical action.
Return the actual S from the primal; use B only to construct its VJP.

The equivalent fixed-chi functional `-Re(chi0^dagger A(U) chi0)` has the same
first derivative at U0. A stationary functional
`2 Re(phi^dagger chi0) - ||D(U) chi0||^2` also equals S at an exact solution.
Neither permits freezing a solve inside an arbitrary original objective.
In particular, freezing chi in `Re(phi^dagger chi)` loses the derivative.
Recomputing eta inside B would double count operator dependence: both vectors
are fixed in that specific bilinear recipe.

For complex U use `G = dS/dRe(U) + i dS/dIm(U)` and
`delta S = Re sum(conjg(G) * delta U)`. For gauge links, independently test
left tangents `delta U = i H U` with Hermitian traceless H before translating
G into any application's momentum/force normalization. Do not copy a factor
or conjugation from another HMC convention without this check.

## Proposed obligations

| ID | Requirement | Current evidence |
|---|---|---|
| Q-MAP | Declare the inverse quadratic operation and D^dagger D orientation; reject unsupported objective/activity choices. Do not silently use this shortcut for arbitrary outputs of a solve. | Synthetic fixture has a fixed mathematical map; no generic dispatch or rejection API exists. |
| Q-PRIMAL | Evaluate the real inverse quadratic action; keep derivative-only B out of returned energies and acceptance tests. | Synthetic and LTK actions compared to independent dense solves; HMC energy uses the actual action. |
| Q-BOUNDARY | Exclude solver iterations, stopping logic, preconditioner internals and Krylov storage from the differentiated call graph. Retain dependence through D(U). | Fixture applies Enzyme to a translation unit containing only D, B and the reverse wrapper; solver is compiled separately without Enzyme. |
| Q-ACTIVITY | Hold saved chi/eta fixed only within the justified VJP. Keep U and active operator workspaces differentiable. | Synthetic and LTK complex U, fixed vectors, nonunit seed; LTK COMMON lifted and scratch localized in a checked binding. |
| Q-ACCURACY | Recompute true residuals against the declared operator; require finite accepted solves before modifying the caller's gradient. State the norm and absolute/relative thresholds. | Synthetic true relative residual, tolerance sweep, max-iteration failure leaves gradient baseline unchanged. |
| Q-STATE | Bind saved vectors to the primal U/parameter/phi state; preserve or reconstruct that exact state until reverse completes. Do not reuse a solve from another configuration. | Synchronous fixture preserves inputs; delayed reverse, mutation rejection and state tokens are proposed only. |
| Q-ACCUMULATE | Apply the incoming scalar cotangent once and add the new contribution to existing owned baselines once. Define output workspace/ghost seeds separately. | Synthetic nonzero baseline and two calls with seed 0.37. LTK additionally checks zero overwritten-ghost sensitivity and unchanged primal/saved vectors. |
| Q-COMPOSE | Compare local bilinear AD and the complete inverse-action derivative separately; solve again at each perturbed U with fixed phi. | Synthetic four coordinates; LTK 1152 real link coordinates, independent dense directional and SU(3) boundary tangents. No distributed composition. |
| Q-OPERATOR | Verify the primal D implementation, adjoint identity, boundary phases and any U-dependent caches against independent references. | LTK W/W^dagger checked against a separate Pauli-matrix stencil, signed boundaries, adjoint law and dense action. |
| Q-PARAMETER | Declare requested operator coefficients and partial/total derivative semantics. Preserve their cache and normalization dependencies, including at zero. | LTK U-only, Csw-only and joint AD; fixed-phi fresh-solve differences at six Csw values on 2^4 and 4^4. |
| Q-BRANCH | Declare the target function at parameter-dependent cutoffs; disclose changes to the physical/program map separately from compiler adaptations. | LTK removes inconsistent small-Csw operator/force gates to define a smooth family; original branch semantics near zero are not certified. |

These are profile obligations, not new universal declarations imposed on every
ordinary SAIGA application. A solver-specific backend rule or a bridge driver
can realize them; a storage adapter alone cannot supply this inverse identity.

## Declared operator-parameter and distributed extensions

The same identity applies to a declared active parameter theta in `D(U,theta)`:
`delta S=-2 Re(eta^dagger (delta D) chi)`, keeping the prepared vectors and phi
fixed within this VJP. Q-ACTIVITY then applies to every requested dependency,
including parameter-dependent caches. State the operator normalization and
parameter-to-physical-variable chain rule. A normalization depending on theta
cannot be discarded merely because the solver uses a normalized matrix.

Numerical preconditioning used to compute the same full-lattice inverse does
not itself add an action determinant. If the intended action is a Schur
complement action or includes a determinant correction, specify and differentiate
those terms separately. This extension does not authorize a blanket stop-gradient
on masses, coefficients or clover caches.

The [CCS profile](ccsqcd-fermion-mpi-v0.md) realizes this extension for gauge U
and replicated kappa, with fixed clover coefficient, full-lattice D, active
clover construction and 1/2/4-rank MPI. It adds global owned residuals, active
halo transpose, logical scalar seed semantics and baseline-preserving replicated
gradient reduction to Q-ACCURACY/Q-ACCUMULATE/Q-COMPOSE. Its executable evidence
is separate from the synthetic and LTK evidence in the table above.

## Accuracy semantics

The target is the derivative of the mathematical inverse action, approximated
to the solve accuracy. It is **not** the exact derivative of a fixed number of
CG iterations or of the tolerance-dependent executable program.

For `r = phi - A chi_tilde`, the solution error is `chi_tilde-chi = -A^(-1) r`.
Thus residual size alone does not give a universal gradient error bound;
conditioning and the operator variation matter. Check residual and derivative
accuracy jointly, tighten solves during finite-difference validation, and
report both step and tolerance sweeps. Recompute residuals rather than relying
only on recursively updated CG residuals or a solver's convergence message.

At each finite-difference perturbation, freeze the same phi and recompute the
solve. If phi was initially generated as D(U0)^dagger times Gaussian noise,
do not regenerate it after perturbing U. That would test a different function.
Choose deterministic initial guesses or otherwise demonstrate independence
from warm-start history to the claimed accuracy.

## Prototype call boundary

The following is semantic pseudocode, not a public SAIGA API:

```text
prepare_inverse_quadratic(U, phi, parameters):
    chi = solve(D(U)^dagger D(U), phi)         # primal only
    verify_true_residual_or_reject()
    eta = D(U) chi
    return Re(dot(phi, chi)), saved_state(U, parameters, phi, chi, eta)

reverse_inverse_quadratic(saved, scalar_seed, dU):
    require_saved_primal_state()
    Enzyme.accumulate_vjp(B, U, dU,
                         const(eta), const(chi), scalar_seed)
```

Saved state may own copies or borrow storage with a proven lifetime. A checksum,
version token or synchronous no-mutation discipline is a binding choice, not
a universal required implementation. Releasing a buffer pool slot or mutating
COMMON/module state before reverse must not invalidate the saved vectors or
operator. No memory-cost claim follows from avoiding a CG tape: saved vectors,
operator AD tape, temporary fields and communication buffers still exist.

## LTK source audit and first implementation slice

Inspection of upstream commit `d1cb032f7851f73f0e9a750ed5c6d258f5d621f0`:

- `HMCwithClover/main.f`: `md` solves W^dagger eta=phi; `action` adds eta^dagger
  eta. Initialization generates phi with `wxvect(...,3)`. Therefore D=W and
  A=W^dagger W have the required orientation.
- `FERMIONwithClover/CGwithClover.f`: `cg0(...,2)` solves W^dagger eta=phi;
  `cg0(...,1)` solves W chi=eta. Together these give chi=(W^dagger W)^(-1) phi.
  `wxvect(...,2)` applies W and `wxvect(...,3)` applies W^dagger. The filename
  is selected by CMake; the separate `cg.f` is not this build's implementation.
- `cg0` tests a squared absolute residual against `eps`; main sets eps=1e-8.
  Exhaustion prints a warning and returns without a separate success status.
  Add a bridge-level residual check and reject failure before a VJP. For the
  two-solve path check W^dagger eta-phi, W chi-eta and W^dagger W chi-phi.
  Small tolerances in each factor solve alone need not imply the requested
  combined normal-equation tolerance.
- `MODULE/f_module.f`: `fshift` reads gauge fields through COMMON /config/;
  module-level temp/temp1/temp2/temp3 are mutable operator workspaces. This
  path requires a distinct explicit-U binding beyond the gauge test.
  A wrapper that copies U into COMMON must demonstrate AD-visible dependence,
  correct shadows and state restoration; copying outside the AD region and
  treating the global as constant would be wrong. Prefer explicit state when
  feasible, while retaining original numerical formulas and recording edits.
- The same module has allocatable field-valued results; `wxvect` allocates x5.
  Compiler descriptors, assignment/runtime calls and active module state need
  a fresh lowering audit. The earlier gauge type-metadata bridge does not
  certify this new call graph. Do not broaden its checks without evidence.
- `wxvect(...,2)` refreshes x's halos despite declaring x INTENT(IN).
  Treat actual mutation as the contract: preserve saved numerical vectors and
  supply a private, correctly initialized input workspace if necessary.
  A deep copy here must be reported, not described as a no-copy adapter.
- `LIBRARY/boundary_fermi.f` supplies signed face halos, with the default
  BC=(+1,+1,+1,-1) from fpara. This is distinct from the gauge full-corner
  halo. Its signs/regions and the gauge halos consumed by W need their own
  map tests. The operator inner product includes owned spinor components only.

Initial bounded LTK slice: serial CPU Wilson operator, Csw=0, chemical
potential zero, fixed hopping parameter and Wilson r, fixed phi, fixed
periodic gauge/antiperiodic temporal fermion boundaries. No even-odd
preconditioning, determinant correction, smearing, MPI or trajectory AD.

Implementation order:

1. Verify original W, W^dagger and factor solves against a tiny dense matrix
   and a separately implemented periodic/antiperiodic Wilson stencil.
2. Differentiate `-2 Re(eta^dagger W(U) chi)` with fixed independent vectors;
   compare all owned link coordinates on a tiny lattice and boundary tangents.
   Resolve COMMON, module workspaces and allocatable lowering at this boundary.
3. Prepare chi/eta with the original primal solver, enforce true residuals,
   and compare against inverse-action finite differences with a fresh solve
   for every perturbation. Exercise seeds, baselines, repeats and failure paths.
4. Only after this passes, connect to the HMC force convention or extend to MPI.
   Operator communication remains active; excluding Krylov iterations does not
   permit suppressing halo adjoints or scalar objective seed semantics.

## Extensions requiring distinct contracts

An active phi contributes `2 Re(delta_phi^dagger chi)` in addition to the
operator term; the current fixed-phi slice must not silently discard it.
Gauge-dependent masses, smearing, clover caches or determinant corrections
likewise require their requested dependencies to remain active.

For a general solve `D x=b` with arbitrary incoming x cotangent, an implicit
solve VJP normally requires an adjoint solve. The quadratic-action shortcut
does not cover that case. Higher derivatives must include changes of the
saved solutions and cannot reuse this frozen-vector first-order recipe as-is.
RHMC shifted inverses, active coefficients, preconditioned actions and log-dets
need explicit additional terms/contracts rather than a blanket stop-gradient.

## Evidence

See [the synthetic fixture](../../examples/inverse-quadratic-fortran/README.md)
and [LTK fermion/HMC fixture](../../examples/ltk-fermion-enzyme/README.md)
for commands, source adaptation, residual checks, independent finite differences,
paired HMC trajectories and timings. LTK evidence is limited to the declared
serial Wilson–clover slice described below. The latter distinguishes unchanged upstream precision
from a shared FP64 correction in SU(3) projection/exponentiation; both analytic
and AD paths receive that correction. Neither fixture establishes MPI support;
the separate [CCS fixture](../../examples/ccsqcd-enzyme/README.md) supplies that
bounded evidence.
The LTK failure test rejects a nonconverged preparation; the synthetic fixture
additionally tests an untouched gradient baseline on rejection.

## LTK active clover coefficient extension

The serial LTK fixture now covers D(U,c)=D_W(U)+c C(U), with active U,
active c=Csw, or both. For fixed phi and validated saved chi/eta, the same
inverse-action rule gives dS=-2 Re(eta^dagger [d_U D+dc C(U)]chi).
The scalar coefficient is numerical state, not inactive metadata.
The supported derivative is partial at fixed U/phi for c-only mode; source
refresh, parameter tuning, trajectory and ensemble derivatives are separate maps.

An active cache must retain every requested dependency even at a parameter value
where its primal contribution vanishes. Rebuild clover inside the AD region (or
provide a correct separate cache VJP); holding the solved vectors fixed does not
authorize freezing the clover matrix. Native primal solves and perturbed actions
must also refresh that cache for the current U/c. Saved vectors and the operator
state must agree through reverse. Current LTK wrappers use synchronous caller
discipline plus a Csw equality guard, not comprehensive version-token detection.

Audit parameter-dependent branches before promising parameter derivatives.
LTK's operator and analytic force use different small-Csw cutoffs. The fixture
explicitly removes both cutoffs in staged sources to define a smooth family;
it does not claim to differentiate the legacy zero neighborhood. Document such
semantic changes separately from compiler representation adaptations.

Evidence: 2^4 and 4^4 with c=0, 1e-6, -0.5, 0.5, 1, 1.7; independent clover
primal/adjoint, a dense action on 2^4, fresh-solve coefficient and gauge finite
differences, coefficient insertion, joint directions, partial activity, nonunit
seeds, repeated baseline accumulation and input preservation. HMC at 4^4 c=1
and c=1.7 compares original analytic and AD forces, trajectories, reversal, energy-error
scaling and timings. See `examples/ltk-fermion-enzyme/results/clover/`.
This does not extend LTK to MPI or higher derivatives.

The [dated Csw report](../../reports/ltk-clover-20261203/report.md) and
[PDF](../../reports/ltk-clover-20261203/report.pdf) record the partial derivative,
finite-difference tables, HMC conservation and matched-allocator timings.
The [archive check](../../reports/ltk-clover-20261203/archive-verification.json)
records compilation and 4^4 execution from the delivered source ZIP.
