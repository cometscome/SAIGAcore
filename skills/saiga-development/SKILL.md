---
name: saiga-development
license: MIT
description: Develop or review SAIGA specifications, field adapters, distributed automatic differentiation, self-consistent and spectral response, and application integrations using contracts and conformance tests. Use for SAIGA development work, not generic Julia or physics questions.
---

# SAIGA development

Keep application-owned types and numerical calculations intact where possible.
Use the AD backend for local differentiation and SAIGA for explicit distributed
semantics and resource lifetimes. Answer in the user's language; maintain this
skill in English.

## License and generated code

This skill and its original supporting material are licensed under the
[MIT License](LICENSE). Keep that file when copying or redistributing the skill.
Using the guidance alone does not require generated code to use MIT or carry a
SAIGA notice. If an output copies or adapts SAIGA code or templates, preserve the
MIT copyright and permission notice in copies or substantial portions.
Preserve the licenses and notices of target-application and third-party code;
source transformation and AD do not remove them. Do not add a blanket MIT header
to generated or modified application files without checking their provenance.

## Keep the shared skill application-independent

Generic content only is a standing publication policy, including requests to
publish or synchronize all changes. Do not include target-application names,
APIs, storage conventions, adapters, workarounds, benchmarks or reports in the
shared skill or generic distribution. Keep that evidence in the separate
integration workspace. Extract reusable contracts and decision procedures with
explicit preconditions; removing a package name alone does not generalize its
assumptions. Guidance for one application must not steer work on another.
Keep necessary language/backend details in their explicitly scoped bindings.

## Separate structural insights from verified improvements

Admit reusable knowledge on two distinct grounds:

- **Structural insights:** mathematical dependencies, storage/lifetime hazards,
  distinctions between APIs, and questions that prevent an incorrect conclusion.
  State the reasoning or inspected-source basis and its preconditions. These
  can be useful without a performance experiment; do not turn a source observation
  into a claim of correct execution or measured benefit in another application.
- **Verified improvements:** claims that an intervention works, saves memory,
  accelerates execution or improves scaling require implementation, independent
  correctness checks and a matched before/after measurement of the claimed
  outcome. Preserve the tested domain and evidence provenance; one successful
  case is not a universal recommendation.

Keep untested intervention plans and ineffective or inconclusive tuning attempts
in integration research records, not in the skill as effective techniques or
empirical lessons. A structural insight established independently of such an
attempt may still belong here on its own basis. Diagnostic questions and
acceptance conditions are useful guidance, not an optimization recipe. Fewer
copies or allocations, a passing build, and another library's implementation
alone do not establish an improvement.

User policies and proposed mathematical contracts are separate from either kind
of evidence. Preserve them as policies/contracts without inventing a benchmark
justification. Updating this skill neither implements nor validates a technique.

## Respect the application's language

Use the target application's implementation language and established build
tooling for new APIs, drivers, examples, tests and code generators. Do not
introduce Python as convenient glue for a C++, Fortran or Julia application.
This applies to optional user-facing wrappers as well as mandatory dependencies.
Adding a different programming-language frontend or interpreter dependency
requires explicit user agreement; when a native solution can complete the task,
implement it without asking to introduce another language. An existing Python
application naturally uses Python; established auxiliary tools are not a reason
to rewrite unrelated code. Native build systems such as CMake/CTest are suitable
for C++/Fortran projects. Keep MPI launch and scheduler control with the caller.
Port validation and output handling into the native entry point rather than
leaving correctness dependent on a foreign-language wrapper. Verify the build,
execution and acceptance workflow under the declared dependency requirements.

## Preserve large numerical data in its native storage

Avoid repacking large tensors or matrices as a primary performance requirement,
not an optional cleanup. Preserve the application's numerical types, physical
layouts and distributed ownership through AD, derivative rules and response
solvers. Do not flatten, materialize a dense copy, gather or replicate a whole
field merely to satisfy an adapter or solver interface. Prefer native operations,
compatible views and reusable layouts/buffers. If a conversion is unavoidable,
establish why the native interface cannot express the operation, minimize its
scope and frequency, and measure its time, memory and communication costs in the
complete calculation. Distinguish metadata-only views from physical copies and
necessary library redistribution from an extra adapter-induced conversion.
See [AD performance](references/ad-performance.md) for validation obligations.

## Use reverse mode for full scalar-objective gradients

Do not implement a full gradient by collecting forward directional derivatives
over input coordinates or basis vectors. Batching those directions, distributing
them over MPI ranks, or explicitly building a Jacobian to transpose it does not
make this an acceptable gradient implementation. Use reverse-mode VJPs and,
for accepted converged solves, an implicit adjoint response. If the required
reverse binding is missing, implement it or report that the full gradient is
unsupported; do not ship coordinate-JVP assembly as a temporary fallback or
claim the gradient task is complete because it passes finite differences.

JVPs remain appropriate for explicitly requested directional responses,
matrix-free response actions, and independent validation. Componentwise finite
differences may validate a reverse gradient; they must not become its production
implementation. This is an implementation policy, not a claim that forward-mode
AD ceases to be automatic differentiation.

## Keep target-application versions selectable

Do not hard-pin the target application's version by default. Use the user's
selected checkout and keep the integration outside it where practical. A
revision recorded for reproducible validation is evidence, not automatically
an enforced compatibility restriction. Do not reject a checkout solely because
its commit differs from the tested revision, or silently switch/downgrade it to
make the integration work. An optional exact-revision reproducibility mode is
distinct from the default integration policy.

Record the actual revision, relevant source hashes and local modifications.
After a version change, rebuild and compare values and derivatives against the
original application entry, including the supported MPI decompositions and
ownership semantics. Passing on two commits with identical numerical bodies
does not establish compatibility with changed APIs or algorithms. Track actual
signature, source-layout, numerical-contract and ABI requirements; report and
repair incompatibilities instead of substituting a different mathematical map.
Keep demonstrated compiler, AD-backend and numerical-library constraints separate
from the application version policy, and explain their scope. Selectable versions
do not imply support for every future release.

## Locate the source of truth

Honor the user's named repository or checkout first. Locate its
`spec/000-overview.md` and `implementations/julia/Project.toml`, and record the
resolved root. If several checkouts match, compare their repository identity
and requested reference files; never silently mix specifications, installed
skill copies or implementations from different checkouts. Ask for the intended
root only when the user's context does not resolve the ambiguity. If the project
cannot be located, ask for its location rather than inventing an API.

Read `docs/capabilities.md`, the overview and the contracts relevant to the task
before editing. Select the named implementation and supported slice before
treating a profile as implemented. Read only the conditional references needed
for the task; update the capability map and README scope when support changes.

- Ordinary application or adapter: `spec/010-kernel-boundary.md` and
  `spec/020-opaque-application-contract.md`.
- Communication, ownership, output seeds, packing or mutation:
  `spec/050-communication-adjoint.md`.
- Adapting to another MPI decomposition, ownership model, collective or
  asynchronous schedule: read [MPI portability](references/mpi-portability.md).
  Treat the block-cyclic companion as one implementation example, not a
  universal storage/communication requirement.
- Prepared operations, buffers, communicators or closing:
  `spec/060-resource-lifecycle.md`.
- Real application types, mixed fields, topology or cache integration:
  `spec/070-application-integration.md`, including its enforcement-gap table.
- Local activity errors or view/permutation integration: also read the relevant
  language binding (`spec/bindings/julia-enzyme.md` for Julia) and operation
  profile, including its linked evidence and executable examples;
  historical compiler behavior is evidence, not a universal workaround.
- Complex contraction, QR or SVD in C++, Julia or Fortran: read
  [the common primitive guidance](references/complex-primitive-ad.md) and the
  companion contract in `implementations/complex-linalg/README.md`. Include
  actual forward/reverse backend tests for the requested languages. For MPI,
  also inspect `implementations/mpi-complex-linalg/README.md` and its distributed
  tests; serial rules do not certify distributed storage or collectives.
- Complex BLAS failures in Julia/Enzyme: read the optional backend support
  section below and `implementations/julia-complex-blas/README.md`.
  Resolve repository paths from the
  located SAIGA project, not the installed skill directory.
- Native distributed tensor or C++/ScaLAPACK integration: read
  [the distributed tensor guidance](references/distributed-tensor-enzyme.md),
  then `spec/bindings/cpp-enzyme.md` and the requested operation profile.
  Distinguish prepared primitive composition from direct AD of package objects.
- Fortran integration: read
  [the Fortran guidance](references/fortran-enzyme.md), then
  `spec/bindings/fortran.md` and the requested operation profile. When using
  Enzyme, also read `spec/bindings/fortran-enzyme.md`. A language contract or
  historical compiler workaround does not certify all Fortran applications.
- Inverse quadratic actions, including common fermion actions:
  `spec/profiles/inverse-quadratic-action-v0.md`. Establish the intended map
  before excluding a solver from AD; no package-specific API is assumed.
- Self-consistent solutions or temperature response through converged solves:
  read [the response guidance](references/self-consistent-response.md) and
  `spec/profiles/self-consistent-response-v0.md`. Distinguish a finite iteration
  program from a converged solution map. For an accepted converged or
  approximately converged solution map, default to implicit response with
  separate primal and response residual checks; keep upstream physical evolution
  active and reject unsupported response domains. If convergence appears stalled,
  consult primary literature and the solver's actual gauge/response implementation
  before changing tolerances or the differentiated map.
- SVD, truncation or forward thermodynamic response: read
  [the spectral guidance](references/spectral-response.md) and
  `spec/profiles/spectral-factor-response-v0.md`. Establish the spectral domain;
  first-order AD plus differences is not second-order AD.
- Randomized factorizations through operator callbacks: also read
  [randomized spectral response](references/randomized-spectral-response.md).
  Verify conjugations, captured-field activity and sample replay against the
  executed program before selecting a derivative boundary.
- Explicit scheduling/versioning, only when needed:
  `spec/030-versioned-execution.md` and `spec/040-distributed-state.md`.

Inspect the corresponding source and executable tests. Specifications contain
both implemented subsets and proposed designs. Treat neither an API sketch nor
a historical test count as evidence of current support. If documents and code
disagree, identify the discrepancy and resolve only what the task requires.

## Preserve the boundaries

- Identify the requested application's existing primal entry by its qualified
  name, defining source, signature and return/mutation semantics before building
  an AD interface. Differentiate that entry, not an agent-invented `evaluate`,
  loss or solver that substitutes for it. Using the application's parser or
  primitives inside a new evaluator does not establish AD of its existing API.
  A helper may expose the original call to the backend or select an explicit
  output seed, but must make that target and any additional arithmetic visible.
  Do not silently add observable aggregation, normalization, solver iterations,
  gauge fixing or stopping criteria. If a changed mathematical map is needed,
  explain the concrete difference and obtain agreement before adopting it.
  Renaming a replacement evaluator after an upstream function is not a fix.
- Default to differentiating an ordinary application function. Inject callable
  communication capabilities; keep SAIGA, MPI and Enzyme imports in the
  integration layer, not the numerical application.
- Do not require a Region Program, footprints, application-wide pullback or
  handwritten local derivatives for an ordinary function the backend can see.
  A separate module is not necessarily opaque to AD. A compiled opaque call
  may require a backend rule or a different compilation boundary; report that
  limitation explicitly.
- Keep activity, ownership, value role, mutation and output semantics separate.
  Record reduction history separately from ownership: an allreduce result is
  both reduced and replicated in its communicator.
  An intermediate workspace may need a shadow even when its gradient is not a
  requested result. Do not replace that shadow with `Const` to silence errors.
- Keep field-specific storage access in adapters. Do not require an
  `AbstractArray` subtype or a whole-field conversion. Do not promote
  lattice-specific shape assumptions into universal tensor contracts.
- Keep the final logical output seed separate from collective pullbacks.
  Preserve preexisting gradient baselines exactly once. Distinguish overwrite
  and accumulate destinations, including their different ghost adjoints.
- Preserve communication ordering and plan lifetime through reverse. Never
  resolve an AD error by making an active communication operation inactive.

## Implement and test the requested slice

Before changing an operator, action, differentiation target or solver boundary,
read the executed implementation and establish its mathematical map. Identify
fixed sources, requested fields and coefficients, normalization, adjoint order,
boundaries, hidden state and mutations. Validate an independent primal when
semantics are uncertain; matching AD and finite differences of the wrong map
is not enough. This is a targeted audit, not a requirement to reread an entire
application for an unrelated edit.

Exclude solver iterations only under a justified operation-level derivative.
For inverse quadratic actions use the profile above, preserve the true action
separately from the derivative-only functional, and reject inadequate solves
before accumulating gradients. Preserve active parameter/cache dependencies,
including at zero, and distinguish a deliberate smooth family from legacy
cutoff semantics. Compiler representation adaptations need separate validation.

State the intended function, differentiated inputs, mutation behavior,
decomposition and supported backend. Choose a small meaningful example before
claiming package-wide integration. Check physical layout, metadata, aliases and
resource ownership rather than assuming a successful toy adapter generalizes.

For a real-package integration, apply the obligations in `070`:

- Classify numerical storage, fixed metadata, borrowed resources and caches by
  their role in the requested derivative, not their field types. Constructing
  a shadow does not imply zero initialization. Zero numerical cotangents only;
  preserve input baselines when accumulation is requested.
- Check the representation reaching the AD rule, not just the caller's
  annotation. Fix a backend representation mismatch at the appropriate
  boundary; do not add an application-wide pullback to hide it. Internal
  annotation support is not automatically a new public driver capability.
- When `communication_shadow` is needed, verify aliasing of the actual shadow
  storage, no writes to primal data, preservation of unrelated cotangents and
  borrowed-resource lifetime. Do not use it to discard requested derivatives
  of coefficients mislabeled as metadata.
- Establish logical owner/component mapping in the actual communicator.
  Duplication does not reorder ranks; equal shapes do not prove plan validity.
  Check output seed rank after any reordering. Distinguish documented
  preconditions from incompatibilities the runtime actually rejects.
- Check the exact region a transfer makes valid. Do not promote a partial
  exchange to a whole-halo/cache-valid event. Separate read-only sharing and
  borrowed metadata from unsupported overlapping numerical writes.

Do not require a particular package's metadata fields, alias constructor or
communicator-reordering strategy from every adapter. Read the profile-specific
contract and report internal-API dependencies explicitly.

Use three independent checks when changing distributed behavior:

1. Intended map: labelled sites/components reach independently specified
   destinations, in the specified wire order.
2. Adjoint consistency: verify the transpose/adjoint law with the appropriate
   inner product and overwrite/accumulate semantics. Matching wrong forward
   and reverse maps can pass this test, so it does not replace check 1.
3. Composition: compare the complete differentiated calculation against an
   independent serial reference and finite differences. Exercise repeated
   calls, existing shadows and multiple MPI decompositions as relevant.

Run relevant regression tests. State whether unsupported configurations are
rejected by a runtime check, checked by the integration, or excluded by an
unenforced caller precondition. Do not claim runtime rejection without evidence;
do not silently reinterpret topology, boundary phases, complex conventions or
storage layout. Scope specification changes to the behavior actually added.
For specification-only work, distinguish required obligations from implemented
checks and proposed tests; do not imply that documentation changes implement
those checks or that historical test results were rerun.

## Diagnose local activity and view failures

Use this procedure when a local backend rejects a requested derivative or when
connecting borrowed views. It does not require every integration to use views.

1. Reproduce the failure with the requested input activity and backend settings.
   Reduce it to view construction and use, separately from contraction and MPI
   when possible. Compare all-active and partial-input cases. Distinguish a
   fixed mathematical index map, AD-inactive metadata, and compiler-known values:
   these are not equivalent. In Julia, `Const(p)` does not make `p` a compile-time
   constant. Compare literal, runtime-argument and specialized representations
   only as relevant diagnostics; do not change the mathematical map.
2. First investigate whether a small primal representation or call-boundary
   change lets the backend differentiate the original numerical implementation.
   Julia call-site inlining or a fixed-view wrapper are examples, not required
   APIs or guaranteed fixes. Keep such remedies in the language/package binding,
   not SAIGA Core. If a custom rule is necessary, target the smallest unsupported
   operation and specify its alias/mutation semantics; do not replace a whole
   contraction or application merely to hide a constructor failure. Inspect the
   backend-selected boundary annotations: registering a custom rule does not
   itself determine which arguments or return values are active.
3. Preserve the requested derivative. Do not activate constant inputs and
   discard extra gradients, remove workspace shadows, or mark active operations
   inactive to obtain a passing test. Respect a request for static activity;
   do not silently enable `runtime_activity=true`. If no supported path is found,
   report the bounded failure rather than changing those constraints.
4. Verify the storage map, not just shapes. For a borrowed view, its cotangent
   must reach the matching parent shadow, never primal numerical storage. If
   writes already accumulate through an aliased shadow view, a second constructor
   reverse scatter would double count. Do not infer that every view constructor
   has a no-op reverse: copied storage or differentiable view parameters need
   their own derivative semantics. Preserve borrowing lifetimes through reverse.
5. Test non-identity input AND output maps, the supported partial-input choices,
   nonzero input-gradient baselines and repeated calls. Distinguish overwrite
   from accumulation by checking sensitivity to the old destination. Test
   read-only views sharing a parent without claiming arbitrary overlapping writes.
   Compare with an independent reference/finite differences. After the minimal
   case passes, return to the real package entry point and the relevant MPI
   composition tests; a toy constructor success is not package integration.

Record the actual call path and backend, including whether a wrapper delegates
to unchanged package code or replaces it. A wrapped fallback passing does not
establish that the default backend works. Preserve the original failure as a
versioned reproducer and rerun compatibility tests after compiler/dependency
changes; update an expected-failure test if the backend gains support.

For a no-copy or in-place claim, separate warmed primal allocations from
cotangent storage, AD tape, communication buffers and replicated-gradient
snapshots. Measure relevant sizes before making memory claims; no primal
allocation does not establish allocation-free reverse or faster execution.
Distinguish peak live memory, cumulative bytes and allocation counts; state
whether stack and external runtimes are measured. For transport metadata,
consider one route per contiguous component block instead of duplicating indices
per scalar, while preserving the independently tested wire and owner map.
Keep language-neutral contracts, binding-specific remedies, and dated evidence
in their respective spec/binding/experiment documents. Local contraction plus
scalar reduction is not evidence for tensor redistribution, SVD or GPU support.

## Diagnose AD performance

For a measured slowdown, memory regression or requested speed comparison, read
[the AD performance guidance](references/ad-performance.md) and the relevant
language binding. Separate compilation from warmed execution and same-code
comparisons from each path's best supported equivalent expression. Profile the
actual derivative, then test suspected causes with controlled variants. If
wrapper differentiation dominates, consider a small reusable operation boundary
while preserving activity, mutation, aliases and saved-state lifetimes. A lower
rule boundary or fewer copies does not by itself imply faster execution.
Keep diagnostic prototypes distinct from validated companion implementations.

For a memory investigation, use [memory diagnosis](references/memory-diagnostics.md):
locate the complete calculation's live peak and its owners first. Choose leak,
allocation-traffic, primitive or size/rank tests only when they answer the
remaining question; they are not a mandatory combined checklist.
When exposing speed/memory policies, also use that reference's policy-resolution
and acceptance guidance; resource priorities must preserve the derivative target.

## Optional complex BLAS support in Julia/Enzyme

When the failure reaches an unsupported complex BLAS call, consider the
existing `SAIGAComplexBLAS` companion before authoring another rule. Inspect
its current source and compatibility bounds; it supplies generic `gemm!` and
two-vector `dotc` reverse rules. Load it
explicitly in the integration environment, not the numerical application.
`using SAIGA` alone does not enable it. Registration affects the process;
check for conflicting rules rather than layering duplicate implementations.

Match the requested operation to the package's supported slice: CPU complex
strided storage, real-valued final loss, first-order reverse of width one, and
constant GEMM coefficients. Do not silently treat requested coefficient
derivatives as constants. Keep unsupported operations explicit; local success
does not establish MPI composition, SVD, GPU or higher derivatives. Diagnose
remaining application activity or mutation failures separately; availability
of a BLAS rule does not authorize changing the requested derivative or
backend settings.

For a native-BLAS claim, distinguish successful AD from Enzyme's bitcode BLAS
substitution. Follow the companion README's dedicated-environment procedure and verify
the effective preference, rather than changing the user's global settings or
inferring native execution from a Julia method name. Disabling substitution
can expose another unsupported boundary, such as `dotc`; diagnose it separately.
Recheck version-specific settings and compatibility after backend upgrades.

Validate with the companion's `test/runtests.jl` and a composition fixture
for the application actually requested by the user. Use
independent finite differences for both real and imaginary coordinates under
the documented cotangent convention. Preserve partial activity, input-gradient
baselines, transpose/conjugation, overwrite/add behavior, borrowed shadow
mapping and saved inputs across later mutation. Check alias rejection before
mutation. Tape copies and reverse temporaries must not be described as
allocation-free execution. Consult current tests and logs rather than treating
historical counts as freshly verified results.

## Integration experiments without an existing AD implementation

When the user requests this experiment, do not copy existing application AD
rules, pullbacks or analytic gradients. Inspect primal APIs and code instead.
Check automatic extension loading: merely avoiding an exported AD function
does not disable its registered rules. Use an isolated test dependency with
the AD extension disabled and assert that it is not loaded. Preserve the
original checkout. Record any source/metadata changes and verify primal source
identity. If isolation cannot be established, report the experiment as
inconclusive rather than claiming independent differentiation.

Distinguish "without existing application AD" from "without handwritten
derivative rules." The complex BLAS companion can satisfy the former while
adding explicit backend rules; it cannot satisfy the latter. Use it only when
consistent with the requested scope, disclose it, and retain the application
extension-isolation and primal-source-identity checks.

An existing AD implementation may be used as an additional comparison only
when permitted and clearly separated from implementation and independent
references. Do not use it as the sole correctness oracle.

## Report evidence and limits

For the collected reusable topics and their locations, consult
`docs/skill-topics.md`. Keep application-specific experiments and reports outside
this generic distribution; retain only justified reusable contracts and examples.

Honor an explicit standing user instruction to synchronize updates to GitHub:
carry each in-scope specification/skill update through validation, publication
and remote verification. Updating the checkout or installed skill alone does not
complete that request. Preserve newer remote changes and unrelated local work;
report a publication blocker explicitly. Without such authorization, this
guidance does not itself authorize publishing changes.

Prepare publication from the current remote revision in a clean checkout when
the working tree contains unrelated or staged experiments. Review an explicit
file set using `validation/distribution-files.txt` and run
`python3 validation/check_distribution.py` there; include required reference
files and recorded evidence, but do not bulk-stage another task's files. Extend
the manifest only after reviewing each addition for the generic-content policy.
Preserve the original index and files. Validate the exact candidate, update the
remote without overwriting newer commits, and verify the resulting remote paths
and content. A clean export check is not numerical validation.

Record commands, versions, dependency provenance, tested decompositions,
results, and untested cases. Separate source changes, adapter code, new backend
rules and unchanged local formulas. Report barriers honestly, including any
primal rewrite or resource cost. In-place primal execution does not establish
low-memory reverse execution. Numerical tests are not formal proofs.

Distinguish AD-backend capability, binding workarounds, SAIGA contract/test
coverage, and implemented SAIGA runtime behavior. A serial calculation can
exercise SAIGA's ownership and mutation contracts while Enzyme generates all
derivatives and no SAIGA runtime is linked. Say so; do not attribute ordinary
backend differentiation or a compiler workaround to a new SAIGA algorithm.

Using this skill in one session demonstrates a guided implementation attempt,
not reproducibility by an independent agent. Keep the task brief and acceptance
criteria reproducible if a later independent evaluation is desired.
