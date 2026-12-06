# Application Integration Contracts

Status: generic integration obligations;
implemented evidence and unimplemented enforcement are distinguished below.

This document specifies what an integration must preserve, not a new required
IR or an additional declaration language. The communication maps remain in
[050](050-communication-adjoint.md), resources in
[060](060-resource-lifecycle.md), and the ordinary-function API in
[010](010-kernel-boundary.md). Julia method names below describe the current
binding; Enzyme annotation types are not language-independent SAIGA concepts.

## 1. Value, metadata, resource and cache are different roles (I-STATE)

### Identify the requested map before its derivative (I-MAP)

For a new or changed action/operator/solver boundary, establish the mathematical
map from the implementation actually executed, including its build-selected
variants and hidden state. Record the correspondence of program variables to
inputs, fixed sources, intermediate solutions and outputs. Specify operator
ordering, boundary phases, normalization and the requested variation. An
independent primal reference tests this intended map; AD versus finite
differences of the same wrong map is not sufficient evidence.

An implicit operation-level derivative may replace differentiation of a solver's
iterations only under its stated mathematical assumptions. It must preserve
the requested derivatives and distinguish the physical output from any
derivative-only functional. A successful local representation adaptation must
be reported as such, with primal equivalence checks; it is not evidence that
the original lowering works unchanged. See the
[inverse quadratic profile](profiles/inverse-quadratic-action-v0.md).

When comparing performance, match the mathematical workload, numerical accuracy,
compiler settings, warmup and allocator policy. Report timing ranges and separate
kernel, solver, complete-application, compilation and memory costs. A scalar
local-gradient timing alone does not establish full-application performance.
Application-specific acceptance conditions belong in the operation profile.

### Requested parameter dependencies (I-PARAMETER)

A numerical coefficient is active when its derivative is requested, even when
its current value is zero or the application stores it beside structural
metadata. Declare partial versus total derivatives, fixed sources and any
parameter-to-operator normalization. Derived caches must preserve every
requested dependency: rebuild them inside the AD boundary or provide the
correct cache derivative. Freezing a solver's saved vectors under a justified
implicit rule does not authorize freezing a parameter-dependent operator cache.

Audit branches that suppress small coefficients before promising derivatives.
State whether the target is the legacy piecewise program or a smooth physical
family. Removing a cutoff is a semantic change, even when the expressions agree
away from the cutoff; report it separately from representation-only adaptations.

For each supported activity combination, validate independent primal semantics,
fresh-primal finite differences, nonunit seeds and repeated accumulation onto
existing field and scalar baselines. Include zero and small coefficients when
those cases belong to the declared domain. A finite-difference test must hold
the declared fixed quantities constant, including sources generated earlier
from the operator. These obligations do not claim active-source, trajectory or
higher-order derivatives without separate contracts and evidence.

A field object can contain differentiable numerical storage, fixed structural
metadata, borrowed resources and mutable derived caches. Classify these by
their role in the requested calculation, not by their language-level type.
A floating-point boundary phase is not automatically active or constant;
an integer index is not a numerical cotangent; a communicator is not owned by
every object that contains a reference to it.

The integration must identify the numerical values whose cotangents are
represented, and the metadata needed to interpret and move them. An active
workspace needs cotangent storage even if its initial value is not a requested
input. This does not require reflection over every field or a new schema from
the application: adapter methods and documented preconditions can supply the
information.

Current transfers differentiate mutable packed numerical values with fixed
topology, layout and coefficients. Differentiating a boundary phase or other
transfer coefficient requires a different, explicitly specified derivative;
copying that coefficient from the primal is not such a derivative.

## 2. Shadow storage and its communication view (I-SHADOW)

For the current field adapter:

- `shadow_like` constructs compatible storage; it does **not** universally
  promise zero initialization. The vector adapter uses `similar`.
- `zero_shadow!` clears the numerical cotangent storage covered by the adapter,
  not communicators, topology, fixed phase values or the primal's caches.
  Call it for a fresh gradient; omit it deliberately when accumulating an
  existing input gradient. Initialize workspace cotangents as required by the
  differentiated function rather than assuming all workspaces are overwritten.
- The optional `communication_shadow(adapter, primal, shadow)` returns a
  communication view. Its default is the supplied shadow. When needed, borrow
  fixed metadata from the primal and alias the actual mutable shadow storage.

The view must not copy a full numerical field, zero existing cotangents,
redirect writes into primal data, modify unrelated scalar cotangents, or create
ownership of borrowed resources. Small wrapper construction is permitted; no
allocation-free claim follows. Only adapter-declared numerical storage may be
written by its transfer methods. Borrowed metadata and resources must remain
valid until those methods finish.

The current Enzyme rule calls this hook before `reverse_exchange!`.
A caller invoking `reverse_exchange!` directly must supply a valid communication
shadow itself; that API does not receive a primal from which to reconstruct
metadata. An AD-internal shadow is not necessarily a standalone primal field.

An adapter may need a version-sensitive primal alias constructor. Record that
internal dependency; it is not a universal requirement on other applications.

## 3. AD boundary representation (I-AD-BOUNDARY)

The backend binding must preserve the requested derivative when its internal
argument representation differs from the user's annotation. In the tested
Julia path, a caller's `Duplicated` field can reach a communication rule as
`MixedDuplicated`; the latter stores its shadow in a reference. The binding
unwraps that reference and applies the same communication adjoint. The adapter
does not need Enzyme-specific dispatch or a local mathematical pullback.

This support is limited to the tested mutable-storage transfer contract and
reverse width 1. The driver's top-level activity dispatch still accepts
`Const`, `Active`, `Duplicated`, and `DuplicatedNoNeed`, not arbitrary annotations.
Internal mixed-field support does not establish top-level `MixedDuplicated`,
batched reverse, active metadata, or replicated arbitrary-structure assembly.
Unsupported combinations must not be made to pass by discarding activity.

A language binding must also preserve the distinction between numerical data
and structural metadata through compiler lowering and ABI boundaries. Truthful
type information may be supplied by the frontend or a validated backend bridge;
this does not change which numerical inputs are differentiated. Raw integer
storage can encode floating-point values, so its machine type alone is not
permission to make it inactive. Record any representation restrictions and
reject unsupported lowering. The experimental [Fortran binding](bindings/fortran-enzyme.md)
describes bounded type-information adaptations and their validation; it does not
extend this document's Julia MPI implementation claims.

## 4. Topology identity and plan validity (I-TOPOLOGY)

The binding must relate each logical owned component to a rank in the actual
runtime communicator and to a local storage location. World rank, Cartesian
rank and application index order need not coincide. Equal buffer lengths,
shapes or communicator sizes do not establish equal ownership maps.

The current Cartesian profile uses `rank = cx + px*cy`. A binding with another
rank convention can order a new communicator by that key; duplication alone
would not perform this conversion. Reordering is one implementation strategy,
not a universal requirement. A future route-based backend could use an explicit
map instead. `SingleReplicated(seed_rank=...)` refers to the **runtime** rank;
bindings must translate an application-root choice if one is requested.

Reusing a plan requires compatible ownership/rank mapping, component meaning,
layout interpretation, boundary/update semantics and resource lifetime, not
the same object identity or the same shape alone. Reuse with distinct fields
is permitted when these conditions hold. Structural changes require a newly
prepared compatible plan; do not change them between forward and its reverse.

**Current enforcement gap:** `validate_cartesian_field` checks field/adapter
type, adapter validation and owned/component shapes. It does not generally
compare application communicator identity, coordinates or a topology version
with the prepared plan. Checking topology during runtime creation alone does
not validate every later field/plan combination. Incorrect same-shape reuse is outside the supported preconditions and is not guaranteed to fail.
A coordinated negative test and plan-compatibility check are future work, not
an already implemented safety guarantee.

## 5. Partial updates and cache validity (I-REGION)

A transfer promises only its specified destination region and update semantics.
The current 2D face transfer excludes corners. Completion does not certify
that all application halo data or derived caches are fresh. An integration
must not set a broader cache-valid flag on the strength of that partial update.
Local writes must follow the application's invalidation requirements.

An integration can mark its mutated workspace dirty, communicate faces and
read those faces explicitly. It must not infer a full-halo validity guarantee.
A cache-aware path must define which regions/epochs it certifies and test stale
corner/cache behavior. There
is no generic cache-update protocol in SAIGA today. This is an operation-level
promise, not a demand for a Region Program for every local numerical loop.

## 6. Aliases and resource ownership (I-LIFETIME)

Separate these cases: read-only sharing of a numerical input; a communication
view aliasing its shadow; borrowed metadata/communicators; and overlapping
primal/shadow numerical storage or conflicting write regions. The first three
are not evidence that the last case is supported. Read-only sharing such as
`mul!(work, input, input)` with a distinct destination does not establish
support for `mul!(input,input,input)`.

For this profile, primal and shadow numerical storage and communication buffers
must obey the disjointness prerequisites in `050`. No general alias detector
is implemented. Fixed metadata may be shared only without conflicting mutation.
Each resource has one owner responsible for release, regardless of the number
of field/shadow/view objects borrowing it. Keep borrowed field metadata alive
through reverse; finish and close plans before their runtime as in `060`.
`similar` may allocate unused application buffers too: correct in-place AD
does not imply a memory-efficient shadow or tape.

## 7. Evidence for an integration claim (I-EVIDENCE)

Record the actual primal operation, dependency revision, backend/thread/device
configuration, supported activities, ownership, mutations and layouts. Separate
unchanged primal code, added application code, adapter/binding code and common
SAIGA changes. Pin or record any internal application API used by an adapter.
Do not generalize a kernel test to its whole library or a single CPU thread to
the multi-thread/GPU execution paths of a portability framework.

When the task specifically excludes existing application AD, additionally
check the loaded dependency path, disabled automatic AD extension registration,
source identity and absence of use of existing derivative helpers. Preserve
the original dependency. This is an experiment condition, not a ban on using
existing AD integrations in ordinary SAIGA work. Extension isolation and source
hashes support the recorded claim; they are not universal call-graph proofs.

Keep intended-map tests, adjoint tests and composed finite differences distinct
as in `050`. A reusable acceptance fixture states the input values or generation
formula, decomposition, output seed, gradient baseline, expected effects and
tolerances. Report unsupported cases and missing rejection tests separately.
AI-skill validation checks instructions; numerical conformance checks code.
Neither proves independent-agent reproducibility or formal correctness.

When claiming memory efficiency, distinguish persistent fields and saved
solutions, numerical cotangents, native solver scratch, AD tape, communication
routes/buffers and temporary copies. For a capacity claim report peak memory;
for an allocation-overhead claim report allocation traffic/counts. When reporting
multiple metrics, keep them separate and state whether stack, runtime libraries,
allocator overhead and whole-process RSS are included. Zero retained
heap growth is not zero scratch use or a proof of no leaks. Prepared transport
buffers may be reusable while route metadata or backend tape still dominates.
Measure the actual local shape and decomposition; tiny halo/owned ratios need
not extrapolate to larger local domains. Record this split for the measured binding.

For a distributed speedup claim, compare identical global inputs, parameters,
accuracy requirements and output semantics (strong scaling), or explicitly name
a different workload model. Check iterations and numerical results across
decompositions before comparing elapsed times. Use coordinated timing boundaries
and report the slowest participating rank, not rank 0 alone or a sum of CPU
times. Separate warm execution from compilation, startup, plan preparation and
validation; disclose any diagnostic-I/O changes. Record process/thread counts,
CPU binding, allocator policy and background-load limits. Repeat measurements
and report dispersion, speedup and efficiency; a correct MPI implementation
or one favorable sample does not establish acceleration. Distinguish an isolated
reverse kernel from the actual action-plus-gradient path including solves.

## 8. Generic evidence and enforcement gaps

| Obligation | Executable reference | Remaining gap |
|---|---|---|
| I-MAP / I-PARAMETER | Integration-specific independent primal and derivative checks; no generic detector | Operator semantics, active caches and cutoff handling require per-binding evidence |
| I-STATE / I-SHADOW | `examples/distributed-primitives-enzyme/test/mixed_field_mpi_case.jl` | Active metadata and general shadow cost |
| I-AD-BOUNDARY | Same mixed-field test and `callable_mpi_case.jl` | Other annotations, widths and backends |
| I-TOPOLOGY | `cartesian_2d_mpi_case.jl`, `matrix_components_mpi_case.jl` | Same-shape incompatible-plan rejection |
| I-REGION | Cartesian face transfer tests | Application cache invalidation and lazy views |
| I-LIFETIME | `transfer_semantics_mpi_case.jl` | Arbitrary aliases and asynchronous lifetimes |
| I-EVIDENCE | Independent references in the generic test cases | External application integration must be tested separately |

Paths in the last four rows are under `examples/distributed-primitives-enzyme/test/`.
The obligations apply to future tensor integrations too; Cartesian face widths
and matrix wire order are profile-specific. Tensor redistribution needs its
own index, ownership, transfer and adjoint contracts before claiming support.

## 9. Native distributed tensor integration obligations

Distinguish primitive rules from an application-wide pullback, and prepared
composition from direct AD of a package's object API. Compare original and
prepared primal entry points against an independent reference. A direct-entry
compiler timeout is inconclusive, not a permanent impossibility result.

A backend may encode a constant pointer argument using a non-null shadow that
aliases primal storage. Establish the actual ABI from generated IR or a minimal
probe, and interpret such sentinels only at that boundary after rejecting active
primal/shadow overlap. Check constant-input preservation and repeated calls;
a successful first selected gradient can conceal corrupted constant inputs.

Test actual remote movement and nonidentity input/output maps. Choose dimensions
crossing native distribution blocks. A nonuniform target or labelled output
can expose permutations that a norm-only loss would hide. Distinguish zero-count
peer messages from empty local ranks, and state which are supported. Validate
finite values before tolerance comparisons so NaN cannot pass through max-based
error accumulation. Same-shape wiring and borrowed ownership remain explicit
preconditions wherever the runtime does not enforce them.

These are integration requirements, not claims of an included C++ tensor runtime.
