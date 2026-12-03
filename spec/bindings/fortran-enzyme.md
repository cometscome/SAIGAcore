# Fortran / Enzyme binding guidance

Status: experimental backend guidance, subordinate to the language-specific
[Fortran contracts](fortran.md) and language-independent SAIGA specifications.
It is application-independent. It does not provide a general Fortran SAIGA
runtime, certify every frontend, or prescribe application field types.

## Backend-visible numerical code

For LLVM-level Enzyme integration, make the selected numerical bodies visible
as compatible LLVM IR/bitcode, or supply a supported derivative interface for
opaque calls. A native Fortran library successfully called by a driver does not
by itself establish that Enzyme can differentiate the implementation. Record
the frontend, LLVM and Enzyme revisions and pass/link order actually used.

Start with the normal supported frontend/backend path. Check the requested
real/complex operations, derived-type layout and input activity, then return
to the actual application operator. Do not substitute a separately rewritten
reference operator and describe that as differentiation of the original code.
The independent reference is a correctness oracle, not the implementation.

## Recover type information only with evidence

Mixed numerical and structural storage may lose type information during
lowering. If a bounded metadata bridge is necessary, audit the source, actual
reachable IR and storage interpretation before adding truthful type hints.
LLVM integer-typed accesses can carry floating-point bits; neither an integer
SSA type nor a field offset is a universal proof of inactivity.

Restrict the bridge to the audited kinds, widths, layout and call graph. Detect
unsupported casts/reinterpretations, indirect or opaque calls, and mixed-storage
cases it cannot justify. Allocation-wide hints require proof of the allocation's
storage type and lifetime, not a blanket assumption about pointers. Prefer
frontend/backend type support where it works and is validated.

A metadata-only claim requires recovery of the original numerical IR when added
annotations are removed. Include negative tests for unsupported lowering and
numerical checks of the differentiated map. Metadata must not change activity,
replace operations or suppress an active dependency. Version-specific metadata
interfaces are backend implementation details, not SAIGA Core requirements.

## Globals, descriptors and runtime calls

Enzyme must receive compatible shadows for active storage, including scratch
and hidden state used by the selected operator. Diagnose active-global failures
separately from unsupported allocatable/descriptor or runtime-call derivatives.
Adding a shadow for a global does not solve every subsequent lowering problem.

Possible scoped remedies include explicit state arguments, local/private scratch,
fixed-size results, or explicit field assignments for a trivial constructor.
Apply a remedy only after identifying the failing boundary and validating the
intended primal equivalence. These are optional binding adaptations, not evidence
of general active COMMON, arbitrary allocation or constructor support.
Preserve activity and side effects; never use Const merely to silence a failure.

Large aggregate initializers may expand excessively during LLVM optimization.
Explicit active workspace arguments with caller-owned zero shadows can change
that representation while preserving the map. Check compile/resource costs and
correctness on the requested larger shape after the adaptation. This does not
establish scalable or allocation-free reverse execution.

## Solver and custom-rule boundaries

For the [inverse-quadratic action profile](../profiles/inverse-quadratic-action-v0.md),
compile or delimit the primal solver outside the differentiated operator graph.
Hold only the mathematically justified saved vectors fixed. Fields, requested
coefficients, active caches and operator communication remain differentiable.
Enzyme generates the operator derivative; the inverse-action identity is an
explicit mathematical boundary rule, not differentiation of the solver.

If a custom rule is necessary for an unsupported primitive, target its actual
boundary and specify aliasing, mutation, activity and lifetime semantics. Verify
that the configured pass pipeline consumes rule registration and selects the
intended rule; registration data alone is not evidence of execution. Preserve
the failing reproducer and the exact working pass order as versioned binding
evidence, without imposing those pass names on every backend version.

## Claim and validation boundaries

Validate U-only or analogous field-only activity, parameter-only activity and
joint activity separately when supported. Include nonunit seeds, existing
baselines, saved-state preservation and independent finite differences. Follow
F-VALIDATE for the capability record, including source/IR changes and rejected
features. A compiler workaround, ordinary Enzyme differentiation, SAIGA contract
coverage and a distributed SAIGA runtime are distinct claims.

Retain versioned failure reproducers with the experiment that needs them.
On upgrades, rerun the raw path and remove a workaround only after validating
the replacement. Dated application experiments may motivate these rules but
are not prerequisites for understanding or using this binding guidance.

## Optional complex product, QR and SVD rules

The [Fortran companion](../../implementations/fortran-complex-linalg/README.md) provides opt-in first-order forward and reverse
Enzyme boundaries backed by shared complex128 mathematical kernels. Its supported
slice is compact serial CPU storage, Q-only full-column-rank QR, and positive
simple-spectrum thin SVD for phase-invariant losses. It specifies saved-state
ownership, input-gradient accumulation and output-seed consumption. Run its
language-specific tests; common formulas alone do not establish binding/ABI
correctness. This is separate from the real square spectral-factor profile and
does not certify arbitrary tensor objects, distributed factorizations or AD2.
