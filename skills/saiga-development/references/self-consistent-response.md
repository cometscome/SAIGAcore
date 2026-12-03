# Self-consistent response and temperature derivatives

Use with `spec/profiles/self-consistent-response-v0.md` in the located SAIGA
checkout. This is guidance for selecting and validating a derivative boundary,
not evidence that SAIGA implements a generic SCF solver. Keep library-specific
bindings separate from the mathematical contract.

## Select the actual map

Read the executed solver and observable before choosing an implicit rule.
Identify the physical residual, branch, constraints, active numerical caches and
the distinction between a fixed iteration count and a converged solution.
Use ordinary AD for setup and postprocessing; supply a solution-level rule
only when the intended map and response equation justify it. Prefer JVPs for
few input directions such as temperature, VJPs for a scalar objective with many
parameters, subject to actual backend/binding support. Current reverse rules do
not automatically implement a forward-mode binding.

For R(z,theta)=0, use A=R_z and B=R_theta with the profile's JVP/VJP signs and
pairing. Include both explicit and state-mediated observable dependence. At
finite temperature, occupations, statistical weights and constraint multipliers
may depend directly on temperature. Do not copy a response formula derived for
fixed occupation/smearing parameters without including these additional terms.
Use the full residual to identify them.

Do not infer eigenvector uniqueness from eigenvalue convergence. Remove gauge
directions with declared constraints or differentiate an invariant subspace when
the observable permits it. Degeneracy within a separated subspace differs from
a gap closing across a retained/discarded boundary. AD cannot manufacture a
classical derivative at a discontinuity. Do not silently regularize denominators.

Require independent primal, linear-response and complete-observable checks.
Re-solve perturbed primals for finite differences, verify the same branch and
vary nonlinear/linear tolerance as well as difference step. Include an observable
with nonzero state sensitivity: a stationary energy alone can hide a missing
response through the envelope theorem. Carry the profile's global residual,
collective ordering, gradient commit and saved-state obligations into MPI tests.

## Finite renormalization algorithms

A finite renormalization loop is not automatically a self-consistent solve.
Temperature may enter only through initial tensors, while normalization history
contributes to the observable. Applying a fixed-point rule only to the final
normalized tensor can lose those dependencies. Establish a separately defined
converged environment or constrained eigenproblem before claiming an implicit
thermodynamic-limit response. State which model and limit it represents.

For finite-step thermal differentiation and opaque SVD boundaries, read
[spectral response guidance](spectral-response.md). It separates primitive
regularity, MPI direction ownership, finite algorithm checks, physical convergence
and higher-order support. Keep application-specific spectra, source revisions,
measurements and implementation plans in the integration workspace.

## Reading the motivating paper accurately

[Schmitz et al., arXiv:2509.07785v2](https://arxiv.org/html/2509.07785v2),
II.1 equations (1)-(5) and IV.1-IV.2, combines forward AD with a custom DFPT
linear-response solve. The transferable design is setup -> solution response ->
postprocessing. The paper's reverse-mode extension is future work. Its DFT
response solver is not a ready-made tensor-factorization derivative. Label generic
adjoint equations and tensor-network adaptations as our proposed extensions.
Section III also distinguishes stable differentiation from differentiability
and perturbation-compatible symmetry restrictions. A paper's demonstrated
higher-order observable does not certify nesting of a different custom rule.
