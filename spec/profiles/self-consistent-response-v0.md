# Self-consistent solution response

Status: proposed language-independent first-order operation contract; no new
runtime or conformance results. A solution-specific rule composes with ordinary
AD for setup and observables. It does not recognize arbitrary solver programs.
Read `010`, `020`, `050`, `060` and the applicable language binding as well.

## Mathematical boundary (SC-MAP)

Declare the requested map and its supported domain:

```text
R(z*(theta), theta) = 0
L(theta) = ell(z*(theta), theta).
```

The state z includes unknown multipliers, occupations or normalization variables
when needed by the physical problem. State the selected solution branch,
constraints, fixed discretization and boundary conditions. A square residual
with nonsingular state Jacobian on the declared constrained/gauge-fixed space
defines the local solution map. An unconstrained singular representation does
not justify applying a pseudoinverse without defining which response it selects.

The target is the mathematical converged solution, approximated to stated
accuracy. A fixed number of iterations defines a different map, including its
initial-state and iteration dependencies. Do not replace that map with an
implicit rule merely because it contains a loop. A small observable change is
not evidence of a small equation residual. Multiple roots and branch switching
require an explicit domain; a derivative at a discontinuity need not exist.

## First-order rules (SC-RESPONSE)

At the converged state, let A = partial_z R and B = partial_theta R. For a
parameter perturbation v and an incoming state cotangent z_bar:

```text
JVP:  A delta_z = -B v
      delta_L = partial_theta ell v + partial_z ell delta_z

VJP:  A* lambda = z_bar
      theta_bar += -B* lambda
```

For a scalar observable, z_bar is supplied by AD of ell; its explicit parameter
contribution is added separately. The star is the adjoint in the declared
pairing. For complex states and real parameters/loss, realify the map or use the
real pairing Re(u^dagger v), including conjugate dependence. A Hermitian
transpose alone is not a generic rule for a nonholomorphic complex residual.
Weighted state representations must define their pairing and adjoint.

For z = F(z, theta), A = I - F_z and -B = F_theta. Implement the required
operator actions using local AD and distributed primitives where supported.
Do not materialize a full Jacobian or inverse by default. A general residual
Jacobian need not be symmetric or positive definite: a CG solver requires a
separate justification; GMRES is one possible nonsymmetric choice. The binding
must expose a verified JVP/VJP or explicit action, not assume backend support.

Hold z fixed only when computing the partial parameter action B. Include all
active numerical dependencies of R and ell, including temperature-dependent
weights, coefficients and caches. Rebuild such caches or supply their derivative
rules. A physical parameter does not become fixed metadata because it lives in
a prepared object. A numerical mixing parameter or preconditioner need not
affect an exact root; distinguish it from parameters of the physical residual.

## Validity and accuracy (SC-ACCURACY)

Check finite state and true primal residual R(z, theta), and the true response
residual A delta_z + B v or A* lambda - z_bar, using the declared operators.
Specify absolute/relative tolerances, norms, zero-right-hand-side behavior,
work limits and failure behavior. Solver flags or preconditioned/recursive
residuals alone do not establish accuracy. Verify constraints and gauge choices.
An inaccurate primal can invalidate an accurate linear solve at that primal.

Small residuals do not give condition-independent derivative error bounds.
Sweep nonlinear tolerance, linear tolerance and finite-difference step separately.
Near a critical point or loss of rank, distinguish physical divergence, branch
changes and numerical failure. Regularization, gap clipping and smoothing change
the mathematical derivative and must be declared, not silently applied.

Reject unsupported/inadequate solves before committing requested gradients;
preserve existing baselines. A multi-stage implementation may accumulate into
temporary deltas and commit after collective validation. This contract requires
that behavior but does not assert an existing runtime implements it.

## Distributed execution and state lifetime (SC-MPI, SC-STATE)

Use the actual communicator, ownership map and inner product. Count partitioned
unknowns once in global norms/dots; do not count replicated values once per rank
unless that is the declared mathematical pairing. Global acceptance and stopping
decisions must preserve matching collective order; a local early return while
other ranks enter a collective is invalid. Plan for numerical rejection, without
claiming general MPI fault recovery.

Apply `050` to communication inside R and its linear actions. The derivative of
an intermediate allreduce includes every use. A final scalar output has its own
logical seed policy. For a replicated parameter such as temperature, assemble
fresh local increments once, then add the old gradient baseline once. Do not
re-reduce an already assembled parameter gradient or a replicated contribution.

The response must use the same state, parameters, layouts, constraints and branch
as the primal. Save them, recompute reproducibly or enforce a documented lifetime
and no-mutation discipline. Keep communicators and backend contexts alive until
all dependent response work finishes. A matrix-free solve still has Krylov,
preconditioner and possibly AD tape storage; no memory/scaling claim is implicit.

## Conformance obligations (SC-TEST)

These are required evidence for a future implementation, not tests run here:

1. Independent primal and small-system response reference. A simple nonlinear
   fixture is m = tanh((J m + h)/T), with J=0.5, h=0.3, T=2 and nearby values
   where |J|/T < 1. For the selected root,
   `m_T = -(1-m*m)*(J*m+h)/(T*T)/(1-J*(1-m*m)/T)`.
   Use `ell=T*m+m*m` so explicit and implicit observable terms are both exercised.
   This scalar fixture does not establish native-package or MPI coverage.
2. JVP/VJP adjoint consistency on nontrivial distributed states; independently
   check routing and normalization so matching wrong maps cannot pass alone.
3. Complete derivatives against fresh-primal central differences, re-solving at
   both perturbed parameters on the same branch. A frozen-state difference only
   tests the explicit term. Sweep step sizes and solve tolerances.
4. Multiple initial guesses/mixing schemes converging to the same branch agree
   within the claimed tolerance. Also distinguish a fixed-count iteration test.
5. Multiple MPI decompositions and reordered communicators, partial activity,
   nonzero/repeated gradient baselines, and global residual/seed semantics.
6. Nonconvergence, singular response, inconsistent constraints, nonfinite values
   and stale state fail according to the declared policy without gradient commits.

Higher derivatives require differentiating the response itself (including A,
B and state dependencies) or a validated higher-order rule. A first-order custom
VJP/JVP is insufficient evidence for Hessians, heat capacities or nested solves.
The envelope theorem only removes state response for an observable stationary
on the same constrained problem; it does not apply to arbitrary postprocessing.

## Source and scope

Schmitz, Ploumhans and Herbst, [arXiv:2509.07785v2](https://arxiv.org/abs/2509.07785v2),
section II.1 equations (1)-(5), IV.1-IV.2, motivates the setup/implicit-response/
postprocess boundary. That paper implements forward AD plus a DFT-specific DFPT
response solver; its reverse-mode extension is future work. The generic VJP,
MPI obligations and conformance fixtures above are SAIGA design requirements,
not results demonstrated for arbitrary tensor libraries by that paper.
