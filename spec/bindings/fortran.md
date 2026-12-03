# Fortran integration contracts

Status: language-specific requirements for a declared, tested AD binding.
These contracts organize integration of different Fortran applications; they
are not a general Fortran AD runtime or a claim that every language feature is
supported. Local differentiation is supplied by the selected backend. Read
[010](../010-kernel-boundary.md), [020](../020-opaque-application-contract.md)
and [070](../070-application-integration.md) for language-independent semantics.
For Enzyme-specific lowering, see [the Enzyme binding](fortran-enzyme.md).

## F-MAP: inspect the executed numerical map

Identify the build-selected routine, actual argument roles, hidden state and
mutations before choosing an AD boundary. Record the equation, output meaning,
active inputs, fixed sources, normalization, boundaries and any solver/caches.
Names, comments and INTENT declarations alone do not establish the executed map.
Validate an independent primal/reference when the semantics are uncertain.
A successful scalar toy establishes only that toy's compiler/backend path.

Keep ordinary application routines and types where possible. Prefer a small
integration wrapper over a replacement numerical implementation. A callable
native binary may be sufficient for the primal but opaque to AD; either expose
compatible bodies to the backend or provide a separately justified derivative
interface. For inverse quadratic actions, use the language-independent
[operation profile](../profiles/inverse-quadratic-action-v0.md) rather than
assuming every iterative solve may be stopped during differentiation.

## F-ABI: kinds, layout and interfaces

Declare and verify the numerical kinds and representations that reach the
backend. Check default-kind constructors, implicit declarations, constants,
complex arithmetic and intrinsic promotion: a later assignment to a wider
kind does not restore precision already lost. If precision is repaired for
comparison, apply the same repair to both paths and record the changed primal.

Record column-major component order, array bounds/extents, derived-type layout,
hidden arguments and integer widths at external-library calls. SEQUENCE alone
does not establish C interoperability; use and verify the relevant interoperable
interface where needed. Fortran module files are compiler-specific. Match module,
object and runtime ABIs; linking successfully is not a numerical/AD ABI test.

A tested explicit-shape array does not certify assumed-shape descriptors,
assumed-rank, allocatable or pointer components, polymorphism, coarrays or
noncontiguous sections. State the supported features and independently check
their actual storage/lowering. Such features are not universally forbidden;
a binding must supply the evidence for each feature it claims.

## F-ACTIVITY: data roles and shadows

INTENT(IN), INTENT(OUT) and INTENT(INOUT) describe language interfaces, not AD
activity, ownership or logical output-seed semantics. Active intermediates may
need shadows even when their initial values are not requested differentiation
inputs. A scalar coefficient remains numerical state when its derivative is
requested, including at a value of zero.

Separate numerical cotangents from fixed metadata, resources and derived caches
inside mixed derived types. Initialize new numerical cotangents and workspace
seeds explicitly. Preserve requested input-gradient baselines when accumulating;
do not zero an entire record if it contains metadata/resources that must survive.
An AD shadow is not automatically a valid application field. Any field-like
shadow view must map to the actual cotangent storage with valid borrowed metadata
and must not alias primal numerical storage.

For complex storage and real objectives, specify the real inner product and
real/imaginary cotangent convention. Do not infer conjugation or force signs
from a language-level complex type or from another application's convention.

## F-STATE: globals, caches and mutation

COMMON, SAVE, module variables, pointers and aliased actual arguments can carry
active state or scratch. Account for every requested dependency and its storage
through forward/reverse, including cross-call updates. A wrapper that copies an
active input into global state outside AD and treats that global as constant
loses its derivative unless a correct derivative boundary preserves the path.

An explicit-argument representation can make a hidden dependency visible. If
used, preserve the intended numerical operation and document changed mutation,
copying, aliasing and lifetime semantics. Do not describe a source adaptation as
unchanged-source differentiation. Keep inputs and saved solve vectors valid
when a called routine refreshes halos or writes despite its declared INTENT.

Rebuild active caches inside AD or provide their correct derivative. Native
primal and finite-difference evaluations must refresh caches for the current
fields and coefficients too. Prepared state must not silently outlive the
configuration or operator settings from which it was derived.

## F-ALIAS: sections, allocations and temporary storage

Check logical index-to-storage maps for sections, pointers and derived fields.
Noncontiguous arguments can introduce copy-in/copy-out temporaries; establish
how cotangents reach their original storage and whether updates accumulate.
Do not claim no-copy behavior from a source-level view alone.

Respect Fortran's alias and definition restrictions. If legacy code relies on
aliased input/output dummies, establish the intended operation and express it
through a valid interface, for example a single in-place dummy when appropriate.
This is a documented adaptation requiring primal and derivative checks, not
general permission to accept overlapping writes or to ignore undefined behavior.

Allocatable results, assignment, initialization/finalization and derived-type
constructors can lower to compiler runtime calls. Diagnose the actual unsupported
boundary. A fixed-size or explicit-workspace binding is a possible scoped remedy,
not a required transformation of every application or proof of general allocation
support. Preserve dimensions, values and lifetimes and measure introduced copies.

If large local aggregates or shadow initialization cause compilation/resource
problems, an explicit caller-owned active workspace may help. Its shadow must
remain active and correctly initialized; marking it constant changes the
requested derivative. Report stack, heap, persistent storage, native solver
scratch and backend tape separately before claiming memory efficiency.

## F-LOWERING: compiler/runtime boundaries

Record compiler, backend, optimization settings, source identity and any source
or IR adaptations. Diagnose opaque runtime calls and lost type information
before weakening activity or replacing whole numerical kernels with handwritten
derivatives. A compiler workaround needs a bounded applicability check and a
reproducer. Reject unknown lowering rather than silently applying an unaudited
assumption. Remove a diagnostic only when its path is proven unreachable in the
supported domain; preserve reachable errors and validation failures.

Separate three kinds of change: representation adaptation preserving the map,
numerical precision changes, and semantic changes to branches or the physical
function. Verify each at the appropriate level. A metadata-only transformation
must preserve numerical instructions and requested activity. Recheck workarounds
when the compiler or backend changes; historical failures are not permanent
language rules.

## F-COMPOSE: communication and concurrency when present

If the operator communicates, apply [050](../050-communication-adjoint.md) and
[060](../060-resource-lifecycle.md) to its actual ownership maps, stages, consumed
halo regions and resource lifetime. Serial halo differentiation and a successful
MPI link do not certify distributed reverse execution. Verify module/header/ABI
compatibility separately from routing and adjoint mathematics.

Declare thread/coarray/MPI use and supported schedules. Do not infer thread
safety from privatizing one scratch array while other mutable globals remain.
No communication or concurrency requirement is imposed on an ordinary serial
kernel that does not use it.

## F-VALIDATE: capability and acceptance record

For each integration, record the supported operation, activity combinations,
types/kinds, shapes, storage/alias model, fixed state and backend toolchain.
Distinguish rejected configurations from assumptions checked only by the caller.
At minimum validate the intended primal, independent derivatives, seed and
baseline accumulation, relevant overwrite semantics, and input/state lifetime.
Exercise the requested nontrivial shapes and supported partial activity choices.

For parameterized operators, include coefficient-only and joint derivatives,
cache refresh, and zero/small coefficients where defined. For solver-based
actions use the operation profile's residual/rejection and fresh-solve tests.
For distributed claims add independent map, adjoint and composition checks.
Document untested features; a published rule or successful small example is not
certification of all Fortran programs or of a general backend capability.
