# Inverse quadratic actions: first-order differentiation

Status: proposed, language-independent operation contract. It defines a common
implicit differentiation pattern, not a public solver API, an automatic code
recognizer or certification of arbitrary applications. Fermion actions are a
representative use case; no lattice package or Fortran implementation is needed
to read this profile. Backend-specific details belong in language bindings.

## 1. Identify the mathematical operation (Q-MAP)

For a fixed source phi and requested real parameters or fields theta, consider

```text
A(theta) = D(theta)^dagger D(theta)
S(theta; phi) = Re(phi^dagger A(theta)^(-1) phi).
```

Require A to be Hermitian positive definite on the declared domain. Equivalently,
D must have full column rank. Declare the operator normalization, adjoint,
boundaries, fixed sources, parameter dependencies and any extra action terms.
Complex inputs are interpreted as pairs of real inputs. Verify the intended
primal map independently before accepting AD versus finite differences of it.

The target here is the first derivative of the mathematical inverse action,
approximated to the accuracy of the solve. It is not the exact derivative of a
fixed iteration count, convergence branch or tolerance-dependent solver program.
For an algorithmic derivative of that program, choose a different contract.
Do not silently apply this shortcut to an arbitrary function of a solved vector.

## 2. Solver boundary and derivative functional (Q-BOUNDARY, Q-PRIMAL)

At theta0, prepare the primal solutions outside AD:

```text
A(theta0) chi0 = phi
eta0 = D(theta0) chi0
S0 = Re(phi^dagger chi0) = ||eta0||^2       # at an exact solution
```

The inverse identity gives

```text
dS = -Re(chi0^dagger (dA) chi0)
   = -2 Re(eta0^dagger (dD) chi0).
```

For the factored operator, apply the local AD backend to

```text
B(theta; eta0, chi0) = -2 Re(eta0^dagger D(theta) chi0)
```

holding eta0 and chi0 fixed only inside this first-order derivative functional.
All requested operator dependencies remain active. The backend differentiates
the original numerical operator; no handwritten Dirac derivative is required.
This is an explicit operation-level implicit rule, not permission to mark an
arbitrary solve inactive. Solver iterations, stopping logic and Krylov scratch
are absent from the differentiated call graph for this rule.

B(theta0) equals -2 S0, not the physical action. Return the true S from the
primal and use it for energies and acceptance. Differentiating
Re(phi^dagger chi0) with frozen chi0 loses the derivative; recomputing eta0
inside B double counts the operator dependence.

For a declared Hermitian positive-definite A without a D factorization,
AD of -Re(chi0^dagger A(theta) chi0) supplies the corresponding first derivative.
A factorization must not be invented merely to fit the factored recipe.

## 3. Representative fermion action and operator coefficients (Q-PARAMETER)

A common pseudofermion action has the form above with D a Dirac operator,
U gauge fields, and numerical coefficients such as a mass or improvement
coefficient. For example, with all other parameters fixed,

```text
D(U,c) = D0(U) + c C(U)
dS = -2 Re(eta0^dagger [d_U D + dc C(U)] chi0)
partial S / partial c at fixed U,phi = -2 Re(eta0^dagger C(U) chi0).
```

The name Csw is often used for a clover improvement coefficient. Its exact
normalization and any coupling to other parameters must be derived from the
chosen operator, not assumed from that name. The example does not require a
particular discretization, gauge group, layout, solver or lattice size.

Support U-only, c-only or joint derivatives only when each requested activity
combination is validated. A zero c does not imply a zero derivative with respect
to c. If C or an operator normalization also depends on a requested parameter,
include those derivatives. If c is computed from another parameter, distinguish
the partial derivative at fixed c from the total derivative through that map.

Keep phi fixed when this profile declares it fixed, even if phi was generated
earlier as D(theta0)^dagger times noise. Regenerating phi after a perturbation
changes the function being tested. This force/parameter derivative is not the
derivative of source generation, a complete HMC trajectory or an ensemble
expectation. An active phi needs the additional term
`2 Re(delta_phi^dagger chi0)` and its own activity contract.

## 4. Cache and branch semantics (Q-CACHE, Q-BRANCH)

An operator cache depending on active fields or coefficients must be rebuilt
inside the differentiated region or have a correct separate derivative rule.
Holding the prepared solve vectors fixed does not authorize freezing that cache.
Native primal solves and perturbed actions must also use caches for the current
state. Preserve dependencies even when a coefficient makes a cache's primal
contribution zero at the evaluation point.

Audit small-coefficient cutoffs and parameter-dependent branches. Declare whether
the target is the legacy piecewise executable or a smooth physical family. Inside
a constant branch its derivative can differ from the smooth family's derivative;
at a switching point the classical derivative may not exist. Removing a cutoff
is a semantic change and must be disclosed and validated, not described as a
compiler representation fix. Independent action and force branches must represent
the same chosen function.

## 5. Solve accuracy and saved state (Q-ACCURACY, Q-STATE)

Check finite solutions and true residuals against the declared operator before
gradient accumulation. State the residual norm, absolute/relative thresholds,
maximum work and rejection behavior. Handle a zero source explicitly when using
relative residuals. A solver's convergence flag or recursively updated residual
alone is insufficient evidence. For a factor-solve implementation, check both
factor equations and the resulting normal equation, not just each factor alone.

For `r = phi - A chi_tilde`, `chi_tilde - chi = -A^(-1) r`. Residual size alone
therefore does not bound gradient error independently of conditioning and the
operator variation. Validate derivative accuracy with both difference-step and
solver-tolerance sweeps. Use deterministic initial guesses or demonstrate
independence from warm-start history to the claimed tolerance.

Prepared vectors must match the primal field, coefficient, source, boundary and
operator state used during reverse. Preserve that state by ownership, borrowing
with a proven lifetime, reconstruction, or a documented synchronous no-mutation
discipline. Version/checksum enforcement is a binding choice, not a universal
requirement; state clearly if the implementation only relies on caller discipline.
On a rejected preparation, leave the caller's gradient baseline unchanged.

The semantic sequence is:

```text
prepare(theta, fixed_phi):
    solve A(theta) chi = fixed_phi             # primal only
    verify finite values and true residuals or reject
    eta = D(theta) chi
    return true_action, saved_primal_state(theta, fixed_phi, chi, eta)

reverse(saved, scalar_seed, requested_gradients):
    require the matching primal/operator state
    accumulate scalar_seed * derivative_of_B_with_fixed_saved_vectors
```

This is pseudocode, not a specified SAIGA runtime interface.

## 6. Cotangents and composition (Q-ACCUMULATE)

For real losses on complex U, use a declared real pairing; one convention is
`G = dS/dRe(U) + i dS/dIm(U)` and `delta S = Re sum(conjg(G) * delta U)`.
Apply the incoming scalar seed once and add each new contribution to the
existing requested gradient once. Preserve scalar and field baselines; define
workspace and overwritten-ghost seeds independently of owned input baselines.

Excluding a distributed solve does not exclude operator communication from AD.
If D uses halos or reductions, its derivative must preserve their adjoints,
logical output seed and ownership semantics under [050](../050-communication-adjoint.md).
Replicated parameter gradients must sum new local contributions before adding
a completed baseline once. Plans and borrowed buffers remain valid through
reverse under [060](../060-resource-lifecycle.md). Serial tests do not certify
this distributed composition.

## 7. Acceptance checklist (Q-VALIDATION)

A binding claiming this profile should record its supported slice and results:

1. Independent primal operator/action, adjoint identity and physical normalization.
   Use a small dense oracle where feasible; do not require dense solves at scale.
2. Fixed-vector bilinear AD, followed by complete-action finite differences with
   a fresh solve and refreshed caches at each perturbation and the same fixed phi.
3. Field-only, parameter-only and joint activity as supported; real/imaginary
   coordinates and mixed directions; zero/small coefficients in the stated domain.
4. Nonunit seeds, nonzero scalar/field baselines, repeated calls, input and saved
   state preservation, and rejection of inadequate solves before accumulation.
5. Requested boundaries and ownership maps. For distributed claims, independent
   routing, adjoint consistency and composed derivatives on several decompositions.

For an HMC use case, additionally verify the conversion from ambient matrix
cotangents to the chosen Lie-algebra momentum force, including signs and generator
normalization. Compare an independent force or analytic force only after primal
and finite-difference checks. Use paired fields, momenta and sources for trajectory
and acceptance comparisons. Test forward/reverse integration and Hamiltonian
`H=K+S` error versus step size; the action alone is not conserved. Short paired
chains do not establish equilibrium ensemble correctness or production stability.

Time matched accuracy, workload, compiler settings, warmup and allocator policy.
Report ranges as well as central values; distinguish force with solves, MD,
complete HMC, compilation and memory costs. No CG tape does not mean no AD tape,
operator workspaces or saved solutions. These are application-validation
obligations, not HMC requirements imposed on unrelated numerical applications.

## 8. Limits and relation to other operations

For a general solve `D x=b` and arbitrary incoming x cotangent, a general implicit
VJP typically requires an adjoint solve. The quadratic shortcut does not certify
that operation. Higher derivatives must include variations of saved solutions;
reusing frozen vectors does not produce a correct higher-order rule.

Numerical preconditioning of the same full action does not itself add a determinant
term. A Schur-complement action, log-determinant correction, rational approximation,
shifted inverse sum or parameter-dependent normalization needs its own explicitly
derived terms. Smearing and active sources likewise retain all requested paths.
No general compiler, solver, allocation or distributed support follows from this
mathematical identity; conformance belongs to a named, tested binding.

Reference for the representative fermion derivation: Nagai, Ohno and Tomiya,
[Lattice Gauge Theory via LLVM-Level Automatic Differentiation](https://arxiv.org/abs/2602.20516),
Supplement S3. This profile adds activity, mutation, state, accuracy and validation
obligations; the reference is not certification of a Fortran backend.
