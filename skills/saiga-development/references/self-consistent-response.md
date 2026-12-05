# Self-consistent response and temperature derivatives

Use with `spec/profiles/self-consistent-response-v0.md` in the located SAIGA
checkout. This is guidance for selecting and validating a derivative boundary,
not evidence that SAIGA implements a generic SCF solver. Keep library-specific
bindings separate from the mathematical contract.

## Select the actual map

For a requested converged solution, make implicit differentiation the default
once the declared primal acceptance criteria are met. This includes a solution
accepted as approximately converged at a stated tolerance. Evaluate the response
at that accepted state, return the primal and true response residuals separately,
and check stability as both tolerances tighten. Do not label approximate-state
response an exact derivative, infer a derivative error bound from a residual
alone, or silently fall back to differentiating a stopped loop after rejection.
Finite physical evolution and explicitly requested finite-iteration programs
retain their ordinary AD semantics; convergence of a downstream solve does not
make upstream state preparation inactive.

Distinguish a gradient with respect to a supplied variational field from a
derivative of the optimization that produced that field. For the former, the
supplied field is the independent input: its previous preparation/optimization
is outside the map, while newly computed environments, normalization denominators
and other active caches remain inside. This does not freeze those environments
or invoke the envelope theorem. For a parameter upstream of preparation, preserve
that preparation's dependence as usual. State whether the returned gradient is
for an extensive objective or its normalized density, and declare the complex
real-pairing convention and any imposed constraints before passing it to an
optimizer.

Read the executed solver and observable before choosing an implicit rule.
Identify the physical residual, branch, constraints, active numerical caches and
the distinction between a fixed iteration count and a converged solution.
Use ordinary AD for setup and postprocessing; supply a solution-level rule
only when the intended map and response equation justify it. Prefer JVPs for
few input directions such as temperature, VJPs for a scalar objective with many
parameters, subject to actual backend/binding support. Current reverse rules do
not automatically implement a forward-mode binding.

For a scalar objective with a requested full field gradient, use the adjoint
response. With `R(z,theta)=0`, solve `R_z^* lambda = L_z` and form
`grad_theta L = L_theta - R_theta^* lambda` using VJPs and the declared real
pairing for complex fields. For `R=z-F`, this is
`(I-F_z)^* lambda=L_z` and `grad_theta L=L_theta+F_theta^* lambda`.
Do not form this gradient, the residual Jacobian, or its transpose by sweeping
coordinate JVPs, even in batches or across MPI ranks. Preserve matrix-free
adjoint actions and check the true adjoint residual. A missing reverse rule is
an implementation gap, not permission to substitute directional-derivative
assembly. Validate the VJP/JVP pairing and complete gradient against independent
differences; retain JVPs as directional APIs and test operators only.

For an in-place residual update, distinguish an output cotangent from an existing
input-gradient baseline. Do not assume that preloading a duplicated mutable
argument supplies the desired output seed: custom augmentation rules can save
that value as a baseline and reset intermediate shadows. Verify the actual
backend's mutable-output contract. An explicit scalar pairing of the updated
state with a constant cotangent is a useful unambiguous pullback boundary; keep
the logical scalar seed and distributed ownership correct. Test this action
against its JVP before putting it in an adjoint linear solver.

Apply the [MPI portability guidance](mpi-portability.md) to container pullbacks
as well as individual tensors. Include empty local partitions and non-root
output seeds in the complete response, not only standalone collective tests.

Keep matrix-free response vectors, residuals and Krylov bases in the application's
native distributed field representation. Matrix-free operator actions alone do
not establish this: inspect adapters for whole-state flattening, dense packing,
allgather/allreduce replication and unpacking at every action. Do not introduce
these conversions merely to satisfy a solver's vector interface. Provide native
copy/zero, owner-local scaling and accumulation, and global scalar inner products
under the declared real/complex pairing. Preserve physical layouts across actions;
validate mismatches instead of silently reordering or gathering. A deliberate
representation change needs separate justification and measured costs. Small
Krylov coefficient arrays (for example a restarted Hessenberg matrix) are not the
field or Jacobian and can be replicated. Check empty owners, nonidentity layouts,
nonholomorphic actions, restarts, true residual rejection and input preservation.
Measure collective payload sizes and per-rank basis ownership as well as time;
more scalar reductions can offset the removal of large-vector communication.
Keep necessary saved-state copies distinct from conversions or global replication.

At a fixed accepted state, repeated adjoint actions share the same linearization
point but have different cotangent seeds. That mathematical observation does not
establish that the backend's pullback is reusable or that caching improves
performance. When an integration tests reuse, establish whether reverse mutates or
frees saved factors, containers, shadows or communication resources. Separate
immutable saved numerical data from per-action mutable work and reset only the
new cotangents, preserving caller baselines. Invalidate prepared data when the
state, parameters, branch, gauge, layout or communicator changes. Test different
seeds in different orders, repeated seeds, nonzero baselines, input mutation and
final cleanup against independent fresh VJPs and the complete gradient. Measure
preparation, action time and peak live memory; avoid duplicating or globally
gathering the tape to obtain reuse. Backend support and these tests must precede
any claim that a cached pullback is implemented or safe. Claim a performance
benefit only after the matched comparison demonstrates it; keep an untested or
ineffective caching plan in the integration experiment record.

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

For a converged environment, distinguish differentiating the update equation
`x=F(x,A)` from differentiating a different characteristic residual `R(y,A)=0`
that defines the same environment, possibly with auxiliary variables. Both are
implicit differentiation mathematically. The latter can avoid nested iterative
factorization pullbacks when the residual uses only contractions, but requires
an explicit map back to the observable state and evidence of equivalent roots,
constraints and branches. It does not replace AD of active state preparation.
Do not substitute either response for a requested finite-iteration derivative.

Useful primary references are [Liao et al. (2019), III.3](https://arxiv.org/html/1903.09650),
[Naumann et al. (2024), Appendix C](https://arxiv.org/html/2308.12358),
[Francuz et al. (2025), IV and VII](https://arxiv.org/html/2311.11894v3), and
[Burgelman et al. (2026 preprint), II.2–II.3](https://arxiv.org/html/2607.15030v1).
These motivate alternative boundaries, not a certified generic implementation.
Fixed-point iteration of the response/Neumann summation needs its own convergence
check; primal convergence alone does not guarantee response convergence. Compare
gauge-aligned environment residuals as well as invariant observables, and preserve
retained/discarded subspace response rather than freezing truncation projectors.

Audit the domain again when changing from trajectory AD to implicit response.
A rule valid only for tangents to a fixed-rank preparation trajectory need not
accept arbitrary Krylov vectors in the state space. Likewise, a horizontal
factor tangent sufficient for an invariant scalar loss need not differentiate
the component-valued update used as a residual. Check the residual's JVP for
linearity and against component-wise differences, before trusting an observable
check. If only a retained spectral subspace is consumed, use a justified retained
operation boundary with a retained/discarded gap; include mixing with discarded
vectors without requiring derivatives of unused null-space bases. Recheck its
forward/adjoint law, gauge convention and complete response. Degeneracy inside
the retained space may require a block gauge; truncating a degenerate boundary
is not made differentiable by this change.

Convergence of spectra or normalized observables alone is insufficient for a
component residual. Declare any phase/basis convention, differentiate it, and
verify that it preserves the intended observable. A changing gauge can prevent
component convergence even when the physical state has converged. Conversely,
a converged primal does not prove that a stationary iteration of its linear
response contracts. Use a justified linear solver and verify its true residual;
do not accept an observable plateau as a substitute.

### Investigate apparent nonconvergence before changing tolerances

Consult relevant primary papers and the executed upstream implementation when
invariant observables converge but components do not. Record a source revision
and separate source inspection from tests actually run. A tensor algebra library
and the solver using it have different responsibilities; locate the solver's
convergence criterion, gauge alignment and response rule instead of inferring
them from the tensor library's features.

Compare observable changes, normalized spectral changes, raw state residuals and
state residuals after a justified gauge alignment. Tensor-wide scalar phases do
not remove virtual-bond unitary rotations, including rotations within degenerate
spectral blocks. Align all connected tensors consistently and verify invariant
observables before attributing nonconvergence to gauge drift. If aligned residuals
also remain large, investigate inadequate truncation, cycles, conditioning and
solver errors; gauge drift is a hypothesis until tested.

An admissible construction can select a reference gauge at the accepted state,
then differentiate an update expressed in those fixed coordinates; another can
differentiate a smooth alignment map. These are not interchangeable. Specify
which reference data are constant, which phase corrections remain active, and
why the resulting response preserves the intended observable. Gauge probes used
inside a Krylov response action must also preserve real-linearity in the tangent.
For example, multiplying a vertical gauge direction by a norm of the input
tangent makes the action nonlinear, even when that direction is invisible to
the observable. Use a fixed linear functional instead and test zero, negative
scaling and additivity before interpreting a failed linear solve as physical
nonconvergence. A random probe
used for alignment must be replayed in perturbation and MPI comparisons.

For degenerate factors, distinguish internal retained-space rotations from a
closed retained/discarded gap. A subspace rule may remove the former, but must
retain discarded-space response and any off-diagonal variation of the retained
core. Omitting small denominators or freezing an active projector is not a
subspace rule. Use [Francuz et al., IV–VII and Appendices A–B](https://arxiv.org/html/2311.11894v3)
for the gauge/subspace distinction; it does not certify an implementation here.

If the component residual is rejected, preserve the failed run. A separately
declared finite-trajectory derivative can still test the executed program, but
must not be presented as a converged implicit response. Record its initialization,
fixed iteration count and whether perturbed runs retain the same stopping branch.
Revalidate any upstream policy that only warns on response nonconvergence; a
returned gradient alone is not evidence of an accepted linear solve.

A largest-entry phase convention can jump when two magnitudes exchange order.
Do not infer a smooth component residual from a successful invariant-loss test.
Use a locally stable convention, for example overlap with a fixed reference,
and declare a nonzero-overlap domain. Include the derivative of that phase and
test the component map under perturbations; an overlap approaching zero requires
rejection or a separately declared coordinate change, not silent clipping.

For performance comparisons, match the accepted primal branch, discretization,
observable, accuracy and MPI layout. Report preparation, primal solve, response
and total wall time separately, including any gauge fixing, setup and repeated
linear actions. Compare a differentiated converged iteration with implicit
response at the same accuracy; a shorter unconverged loop is a separate baseline.
Forward differentiation of one temperature direction can be cheaper than an
implicit solve. Do not promise a speedup from removing the iteration tape alone.

To investigate iteration-count dependence, distinguish naturally harder inputs
from controlled changes of the iteration algorithm. Under-relaxation
`F_alpha(x)=(1-alpha)x+alpha F(x)` preserves a fixed point for nonzero constant
alpha, but multiplying the residual by alpha also changes the apparent stopping
accuracy. Accept against the original residual, and disclose whether the response
uses the original or scaled equation. Label this a controlled experiment, not a
demonstration of performance near a physical critical point. Record both primal
iterations and response actions: their costs can grow together. State whether a
loop reverse saves operation tapes or checkpoints states and recomputes each
update, since that changes the baseline's work and memory.

When using implicit gradients in optimization, keep the inner primal and response
acceptance separate from outer stationarity. Declare the norm, parameter/gauge
representation and gradient threshold; energy decrease or a plateau alone is
not convergence. Validate gradients away from stationarity and at accepted
endpoints. Tightening the outer threshold or approximation dimension can expose
new branches or numerical instability; retain those attempts instead of
presenting an earlier approximate stopping point as a stricter optimum.

For an end-to-end finite iteration map, write the dependency chain explicitly:
`z0=G(theta)`, `z[k+1]=F(z[k],theta,omega[k])`, `L=ell(z[K],theta)`.
Include initialization, every active update, normalization and the final
observable denominator. A state supplied to an isolated primitive as an input
may become an active intermediate in this composition. Fresh-primal finite
differences must rebuild it; differences with a saved environment test only
a partial derivative. Record actual iteration counts and threshold branches.
A stopping predicate can be discrete control without freezing the numerical
updates it governs. This gives a branchwise finite-program derivative, not an
implicit derivative of a converged solution.

When the loop contains spectral truncation or randomized updates, also apply
the complete downstream gauge test in
[randomized spectral response](randomized-spectral-response.md). Neither local
regularity checks nor an isolated factor rule establish composition correctness.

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

## Thermal preparation and cached evolution operators

For a temperature-independent Hamiltonian and `k_B=1`, an energy-per-site
observable gives `c=-beta^2 * du/dbeta` with **first-order** AD. This differs from
`c=-T*f_TT` for free energy; do not demand second-order primitive rules for the
energy route. The preparation of the thermal state must be active, not only its
measurement. If the Hamiltonian also depends on temperature, specify that family
and include its explicit dependence before interpreting a derivative as heat
capacity or comparing with an energy-variance oracle.

Trace parameter dependence across preprocessing and files. A solver can accept
already exponentiated gates and use its temperature variable only as an output
label. Differentiating that label misses the physical dependence. Reconstruct
or refresh gates inside the differentiated map. A fixed Hamiltonian's cached
eigensystem can remain constant when only the exponential weights depend on
inverse temperature; this does not authorize freezing an eigenbasis when the
Hamiltonian is an active input.

Define the finite discretization family. One choice keeps the entire prefix of
step counts fixed and scales all step widths to change final inverse temperature.
Scaling only the last group or appending steps defines another finite algorithm.
Fresh-primal differences must rebuild all active gates using the same choice.
A spline derivative across outputs with changing step counts is a useful physical
comparison, not an exact oracle for the derivative of a fixed-step program.
Compare energies first, then derivatives, and separate finite-difference step,
evolution step, truncation, environment convergence and interpolation errors.

Audit the physical initialization before attempting the complete AD build.
Identity/product-state starts can have exact null spaces even when random tensor
fixtures pass. Check the actually consumed QR outputs and spectral domain across
the preparation, not just the later environment. A Q-only reverse rule cannot
support a computation that consumes R; a full-rank factor rule does not become
valid at a rank-deficient initialization. An invariant downstream map may still
be smooth, but needs its own justified factor/subspace response and tests. Do not
perturb the initial state, clip inverse factors, or replace the native trajectory
merely to obtain an accepted derivative.

For complex thermal maps, validate the intended primal density update as well
as AD/finite-difference agreement. A complex dtype with real-symmetric test
operators can hide a swapped transpose/conjugate axis. Use a genuinely complex
Hermitian Hamiltonian and check the evolved density, Hermiticity, normalization
and a small exact thermal observable. Jointly establish operator index order and
conjugation: differentiating a wrong primal correctly is not a physical response.
Keep a detected upstream discrepancy, a proposed primal fix and AD validation of
that fix separate; do not silently apply a numerical change to claim native-source
reproduction.

When reproducing an existing example, keep the original primal baseline,
same-program derivative tests and the physical reference separate. Report
nonconvergence in the unmodified example before attributing a discrepancy to AD.
If only a plot is available, label digitized values and their resolution; they
are not the original numerical dataset. Agreement of an independent small model
does not certify reproduction of the requested application example.

Before tuning convergence or derivative rules, audit the reference conditions:
model/operator normalization, state initialization, all discretization groups,
measurement grid, truncation dimensions, stopping rules and postprocessing.
Compare the source inputs bytewise where possible, then compare the generated
numerical operators and effective runtime defaults; identical source files need
not produce bitwise-identical gates across preprocessing versions. Record the
reference figure/data revision separately from the executable and dependencies.
A revision that introduced a figure does not prove which environment generated it.

Include the numerical backend and process layout in a finite-iteration baseline.
A single process with a distributed backend need not reproduce the serial backend's
factorization path. Test all requested physical regimes; agreement in a smooth
regime does not certify a critical or rank-deficient one. If roundoff-scale gate
changes or rank counts affect a stopped observable, retain those results as
sensitivity evidence. Do not tune unspecified settings to fit a plot, substitute
a more-converged run for the documented baseline, or present matched inputs as
proof of matched outputs. Keep unknown reference build/runtime conditions explicit.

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
