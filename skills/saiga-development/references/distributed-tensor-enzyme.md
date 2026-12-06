# Distributed dense tensors / native C++ / Enzyme

Read this for native distributed tensor integration, including distributed BLAS
and physical tensor redistribution. Prepared operations are an optional boundary,
not a requirement imposed on every integration.
Locate the SAIGA checkout and read `spec/bindings/cpp-enzyme.md`,
`spec/profiles/distributed-tensor-contraction-v0.md` and relevant `010/050/060/070`
contracts. Inspect current source and executable evidence before applying a
historical workaround.

When the target uses a different decomposition or communication schedule, first
use [MPI portability](mpi-portability.md) to select the ownership, assembly and
AD boundary. Keep native C++ ABI details in this reference.

## Establish the real numerical path

First identify the existing package function the user wants differentiated:
qualified symbol, source/revision, signature, active arguments, selected output
or mutation, and fixed inputs. Show its ordinary call next to the derivative
call. The derivative target must remain identifiable from that interface; an
agent-defined evaluator with hidden observable/solver semantics is not a
substitute. An adapter in the same language is not automatically the native
application API.

Keep the original function body in the compilation path where possible. If a
thin helper is needed for backend ABI or scalar output pairing, disclose its
complete extra arithmetic and test the original call independently. Distinguish
the original output from a normalized ratio or sum assembled by the caller.
For stateful calls, distinguish fixed existing state, updated state and an
implicitly solved state. Do not substitute a custom convergence/gauge map for
the upstream solver while claiming to differentiate the same function. Source
edits and semantic deviations require explicit evidence and disclosure; a
replacement algorithm requires agreement. Compare finite differences of the
original entry, not only of the helper's separately reconstructed calculation.
When direct AD is still unsupported, name the failing original entry and report
the remaining gap instead of presenting a replacement evaluator as completion.

Trace the package's actual contraction through lazy metadata changes, physical
redistribution, matrix multiplication and final reduction. A lazy transpose
need not move data; a reshape or regrouping of contracted axes may. Separate
integer position messages from the active numerical payload they describe.
Identify the actual communicator, process grid, matrix descriptors, local
leading dimensions and logical-to-local mapping. Do not derive ownership from
MPI_COMM_WORLD rank or equal buffer shapes.

Try the ordinary application entry first. If compiler representation or opaque
library boundaries require a prepared adapter, state the changed boundary and
compare it against the original package entry. Preserve source identity. A
prepared path using unchanged package primitives does not establish direct AD
of the package's object API. Retain bounded direct-entry diagnostics; a timeout
is inconclusive and not a permanent expected-failure condition.

Before replacing an owning object with a prepared view, try binding a rule to
the original primitive symbol while linking its unchanged numerical definition.
Separate a missing IR dependency, exception lowering, activity adaptation and
object lifetime failures. One failed compilation does not establish that the
original API cannot be differentiated. Record any required compilation flags;
successful normal execution does not certify exception paths.

A registered derivative does not necessarily prevent backend type analysis from
traversing the original owning-object implementation. Profile the compiler before
attributing long compilation to a numerical failure. For an audited primitive
with a complete active rule, one possible binding boundary exposes only its
declaration to AD and links its unchanged native definition separately. Removing
that body from the AD module is not permission to declare the active operation
inactive. Preserve the exact ABI, borrowed aliases, shadow construction and
destruction; metadata methods also retain their ordinary native lifetimes.
Compare the original primal and the complete differentiated composition against
independent differences after changing this boundary. Record the tested backend
and module transformation rather than prescribing it to every application.

For a type-polymorphic application callback, consider instantiating the same
unchanged body with native tensors for the reference and prepared views for AD.
This preserves contraction ordering and captured-input wiring without manually
reimplementing the application schedule. Verify source identity and compare
elementwise labelled outputs, not only a norm. State the signatures/layouts
supported by the prepared overloads; reusing a template body does not establish
general object-API differentiation. Keep active captures explicit. A frozen
capture needs an owned snapshot and a stated refresh boundary; it cannot later
become active without changing the derivative contract. Test zero directions
separately from static Const activity, since they need not select the same
backend rule ABI.

For opaque distributed BLAS, keep operation-level VJPs in the binding. Preserve
the native backend and use distributed products for its reverse when supported.
Do not replace the full application derivative to conceal constructor or
communication limitations. Report hand-written primitive rules separately from
compiler-generated local derivatives and from test-only analytic references.

## Promote an application fixture to a reusable input interface

Use the application's native parser and observable selection semantics before
inventing model-name switches. Derive topology, site counts, component extents,
coefficients and normalization from the executed input. Auxiliary sites need
not count as physical sites. Respect the original treatment of repeated keys,
operator products and directed displacements; summing every parsed record can
differ from an application that assigns into a keyed measurement map.

Preserve heterogeneous component shapes in both input and gradient output. A
packed gradient needs explicit per-component offsets and logical axis order;
an equal-shaped stack is not a general field interface. Validate checkpoint
metadata and all distributed checkpoint members before entering numerical MPI
traffic. A different save-time rank count is distinct from a different logical
input and should be tested through native redistribution.

For complex operators, establish the input's bra/ket ordering from the actual
contraction. Test against a complex Hermitian, non-real-symmetric oracle using
independently specified components. Transposing the reference until values agree
does not establish the intended convention. Distinguish reproducing the native
observable from changing its physics, and document any proposed primal correction.

Test a promoted interface beyond its original fixture: heterogeneous shapes,
nontrivial topology, directed couplings, auxiliary components, and a non-product
input as appropriate. Keep parser coverage, numerical-rule domain and complete
derivative evidence separate. Accepting a file is not proof that every solver
mode in that file is differentiable; require an explicit recorded override if
the user chooses a different numerical algorithm. Package the full source build
and a runnable acceptance matrix, not references to cached AD objects or an
earlier experiment's temporary directories.

Treat the user-facing language and build dependencies as part of the integration
contract. Respect the application's language by default; introducing a different
language frontend or interpreter dependency, even an optional one, needs explicit
user agreement. A script that launches a native derivative is not a native
application API. Expose the native value/gradient call and place mandatory input
validation, failure handling and result output in that path. Keep the user's MPI
launcher and placement under their control. Test
the direct executable and a native caller, including failure cases; correctness
through an optional scripting wrapper does not certify the unwrapped entry.
Keep MPI initialization and finalization with the caller, and destroy borrowed
distributed objects before finalization. Test native checkpoint redistribution
between save-time and load-time process counts and preservation of accepted
outputs after a rejected invocation.

A separate AD compiler invocation does not automatically inherit an MPI compiler
wrapper's implicit header paths or definitions. Resolve the actual MPI build
properties for both invocations without replacing the wrapper by its symlink
target or copying unrelated C++ standard-library include paths. Validate the
source generator, derivative generation, native link and executable tests from
the delivered build system. Preserve independent reference provenance when
porting tests; a native rewrite of a launcher is not new derivative evidence.
If language independence is claimed, inspect build/test commands and exercise
the workflow with the excluded interpreter unavailable or rejected. Ensure
assertion-based numerical tests remain enabled in optimized test builds.

## Validate the backend ABI, including partial activity

Inspect generated IR or a minimal rule probe for the exact pinned backend.
Rule signatures may duplicate integer handles as well as pointers. Constant
pointer arguments may arrive with shadow equal to primal rather than null.
Establish the convention for the selected backend; do not assume a universal
null/alias rule.

Audit the linked IR before running a large AD pass. A registration translation
unit that only casts an operation address can emit a declaration without the
operation's typed parameters. Depending on the IR linker and input order, this
can replace the declaration used by actual numerical calls, even though the
calls still carry their original arguments. Check the linked callee signature,
hidden output pointer and call arity against the real ABI. Preserve a single
concrete declaration through compilation/linking; do not infer parameters from
an untyped registration or change the numerical call to satisfy it. An isolated
registration-only fixture should omit unrelated operation registrations. Record
and test the pinned linker behavior; this is not a universal required file order.

Inspect rule reachability after each pre-AD optimization stage. A backend may
consume registration globals and retain only metadata references to augmented
forward/reverse functions; ordinary global dead-code elimination can then drop
those functions and leave null metadata operands. This can pass forward-only
tests and fail when reverse mode first uses the rule. Preserve the registered
functions as live roots, or omit that elimination stage between registration
and AD. Check the actual intermediate IR and rerun reverse composition before
changing numerical rules or attributing the crash to unsupported mathematics.

For an opaque complex scalar return, distinguish its floating-point components
from an aggregate containing pointers. A missing return-type fact can make a
reverse call handler receive an unresolved pointer-shadow placeholder even
though its numerical cotangent is handled separately. Inspect the inferred
type and generated split augmented/reverse functions. When the native ABI
proves the return is purely floating-point, supply the backend's return-type
annotation before AD; do not classify arbitrary aggregates this way or replace
an unresolved active value with zero just to pass the verifier. Test composed
reverse derivatives, including real/imaginary output seeds, against independent
differences and a JVP/VJP pairing. A successful IR verification alone does not
establish that the numerical cotangent reached the inputs.

Registration and activity adaptation are separate checks. A backend may consume
a registration yet reject a mixed-field constant pointer when constructing the
rule call. A supported call-handler interface can select shadows from the
backend's activity information without freezing an input in a plan. Inspect
the actual call sites, including captured references: outlining an aggregate
can lose a field's static activity. Selective inlining is one possible remedy,
not a universal requirement or permission to activate constant inputs.

For an owning object returned through a hidden output pointer, a zero tangent
may still require a valid shadow object with shape and layout metadata. Do not
replace that object with a null data structure merely because its numerical
derivative is zero. Preserve the input shadow's physical layout when adding a
pullback; an overloaded addition may itself redistribute or replace its storage.

Audit mutations of discrete layout metadata as well as numerical writes.
A lazy axis permutation may leave the primal buffer untouched while changing
the logical meaning of every entry. Its shadow must undergo the same metadata
transition, and reverse must restore the preceding logical interpretation
before earlier producers consume cotangents. Declaring index arithmetic inactive
does not implement that transition. Test such operations within a contraction
chain; checking buffer values or shape alone can miss a stale shadow axis map.

Reject active primal/shadow overlap before calling the backend; only then decode
its documented constant sentinel in the rule adapter. Otherwise a constant input
can be overwritten by its supposed gradient, with errors visible only on a
second call. Exercise all-active and requested partial selections, verify
constant-input data directly, and repeat onto nonzero input baselines. Do not
activate constant inputs and throw away their derivatives to avoid this issue.
Empty arrays may use identical null pointers for distinct logical roles: choose
an unambiguous representation or reject that configuration explicitly. Zero
messages to a peer are a separate and often supported condition.

## Redistribution and collective composition

For a prepared Alltoallv route, record pack order, per-peer counts/displacements,
received destination positions and source ownership. Check supported count widths
and destination coverage before payload traffic. A complete permutation permits
an inverse route; nonbijective routes require their actual transpose with sums.
Reverse sends destination cotangents in forward receive order, swaps the count
and displacement roles, then adds through source packing positions. Overwrite
consumes destination cotangents; accumulate retains them. A correct rank with
wrong within-message ordering is still a wrong derivative.

Keep final logical output seeds outside collective pullbacks. Every use of an
intermediate allreduce, including non-root uses, contributes in reverse.
Replicated input gradients are baseline + sum(new deltas), never
sum(baseline + local delta). Test a nonunit seed on a nonzero rank in a reordered
communicator and an intermediate collective consumed differently on each rank.

Match collective call ordering even for partial activity and zero numerical
coefficients. Rank-dependent selection or local early errors must be checked
collectively before entering incompatible communication. This is not a fault
recovery guarantee for MPI/runtime/allocation failures.

## Saved state and lifetime

Audit the requested derivative mode in isolation as well as inside the numerical
comparison driver. A driver that also runs JVPs and finite differences can
attribute their retained allocations to a VJP incorrectly. For excessive peak
memory, follow [memory diagnosis](memory-diagnostics.md) to identify live owners.
Use repeated calls and a memory checker when investigating a leak or changing
ownership/destruction; they do not substitute for peak attribution. Separate
application tapes from runtime initialization rather than dismissing retained
storage as MPI overhead or hiding it with blanket suppressions.

Fixed route metadata, numerical operands and native library scratch have
different lifetimes. Holding a plan alive does not save input values. Mutate
operands and reuse scratch between augmented forward and reverse to verify
saved GEMM operands. Keep matrix descriptors, BLACS context and communicator
alive until reverse completes. Distinguish explicit close rejection from
unimplemented destructor-time or forged-handle detection.

Local adapter copies, cotangents, saved operands and packing buffers all cost
memory. Record those costs and do not infer no-copy or scalable execution from
native BLAS use. Do not free an application-owned communicator or globally close
BLACS from a borrowed adapter; application/test teardown owns that decision.

Check allocation and deallocation across opaque constructors as well as numeric
answers. A backend can drop frees whose allocation it cannot match, leaving a
numerically correct derivative that leaks. Preserve the original primal
destructor and make ownership of reverse shadows explicit. If a producing rule
owns a shadow through its pullback, coordinate its destructor rule with that
specific lifetime; a no-op destructor pullback is not valid for arbitrary
objects or other constructors. Test with a memory checker and repeated calls.
Only genuinely discrete metadata operations may be declared inactive.

Track value versions when native assignment replaces a factor, changes its
shape, or moves its storage. A shadow cannot merely follow the primal move if
the producing operation still needs that shadow in reverse. One valid strategy
retains the destination's previous shadow on a tape, initializes the new output
shadow, routes its cotangent to the source, then restores the previous version.
Coordinate this with constructor and destructor ownership. Exercise truncation,
reassignment and repeated accumulation, including dynamically resized replicated
coefficient vectors; their cotangents still require the declared collective sum.

Test nested numerical functions as well as one combined reverse function. A
backend can internally split a callee into augmented forward and reverse even
when the public request is combined reverse. A temporary scalar's shadow may
exist only in the reverse function. Capturing an inverted pointer during the
augmentation is then invalid: generated calls can contain an undefined pointer
and silently lose the coefficient response. Resolve that shadow in the reverse
handler, or use a backend-supported value-adjoint interface with a verified
lifetime. Inspect generated calls and test a nonlinear scalar coefficient
produced inside a loop; a direct-field pointer test may not expose this case.
Keep the remedy scoped to the tested backend interface and revision.

When a numerical entry only writes its observable to a file, an output tap may
expose the already-computed scalar to AD without recreating its aggregation or
normalization. Record the exact insertion and compare against the ordinary
application's serialized value. An unchanged checkout does not mean an unchanged
compiled translation unit: disclose generated instrumentation and any checked
fixed-metadata specialization, and retain compatibility checks for the consumed
source. Do not claim unsupported modes work because a specialized build succeeds.

When the reference executable also links generated AD objects, inspect symbol
resolution as well as source provenance. Weak template instantiations or shared
library interposition can redirect an apparently ordinary reference call into
an instrumented definition. Keep the reference entry bound to an independently
compiled original body, and record the link or runtime binding evidence. Emit
required native container/runtime symbols separately when retaining a generated
translation unit would also export modified application entry points. Rerun
value and derivative comparisons after changing that link boundary.

Match inactive formatting/timing boundaries by the actual callee owner and
audited effects. A mangled application symbol can contain a standard-library
type through its arguments; substring matching that type can accidentally mark
the entire numerical entry inactive. Check the generated differentiation target
and require a nonzero sensitivity test against the original numerical function.

An owning container adds a second lifetime boundary around its numerical
elements. Coordinate container allocation, element construction, assignment,
resize and destruction; independently correct element rules do not guarantee
correct container reverse. If the original container operation needs its own
rule, retain its primal implementation and explicitly route element cotangents
while restoring earlier buffer versions. Do not let both generated container
cleanup and element/producer rules free the same shadow allocation. Test nested
calls, copies, growth/shrinkage, nonzero baselines and a memory checker.

A loop may reconstruct an object at the same address on each iteration. An
address is not a value version: a tape retaining only that address can read a
later object or an already destroyed shadow. Preserve and restore the owning
shadow storage at the matching lifetime boundaries, including container element
addresses. Test at least two iterations of a non-inlined callee, not only repeated
independent top-level calls. Coordinate this with producer pullbacks and verify
that every allocation is freed exactly once.

Include backend recomputation in the lifetime audit. A generated reverse
function can replay a numerical prefix or load shadow storage before a custom
reverse handler restores that object. A producer/destructor pair that passes an
isolated test can therefore fail inside a nested application. Inspect the
executed reverse prelude, then test a backend-supported caching policy or a
narrower rule boundary. Do not assume that disabling recomputation is universally
necessary or sufficient. Record the backend revision and settings, rerun the
whole composition and memory checks, and account for the changed tape cost.

Audit native methods returning an alias of an argument. The backend must not
interpret that return as a separately owned shadow allocation. If an internal
compiler representation duplicates lifetime ownership, a proven return-argument
identity may be expressed before AD while retaining the original mutating call.
This is a backend/binding normalization, not permission to assume that arbitrary
reference-returning methods return their first argument. Retain a minimal
reproducer and recheck after compiler upgrades; do not suppress duplicate frees
at runtime or claim success from numerically correct output alone.

Inactive metadata can own heap storage and mutate it. Inactivity is not a
`nofree` promise. A compiler may preserve opaque calls by synthesizing variants
that suppress deallocation, including frees inside resize operations. Inspect
the generated calls when memory checks fail. Preserve ordinary metadata lifetime
only after proving reverse no longer borrows its storage, for example because
numerical tapes copied the required indices. Do not assert false memory-effect
attributes or make all metadata destructors no-ops to bypass compilation.

## Make the differentiated entry usable by a native caller

Distinguish an internal test executable from a consumable library interface.
Provide and test a separate caller project using the public headers and intended
link targets. State whether users need original sources, a matching native
library, generated derivative objects or an installed package; do not imply that
an existing executable alone supplies a source-level AD integration. Keep ABI,
MPI and numerical-library compatibility requirements explicit, and propagate
build requirements to consumers rather than relying on incidental test includes.

Return gradients in the application's native distributed storage. Document the
complex pairing convention, input preservation, output side effects, collective
participation and concurrency restrictions. Test a caller-owned scalar
composition against the original numerical function and its explicit scalar
arithmetic. Reusing a first derivative in another calculation does not establish
AD through that derivative API, higher derivatives or an enclosing optimizer.

## Acceptance evidence that catches plausible omissions

Use three independent checks: labelled intended routing, adjoint identities and
complete composition against an independent numerical reference. Require finite
primal, gradient and reference values before tolerance checks; reductions such
as `max(error, abs(actual-expected))` can silently discard NaN and report success. Include
nonidentity input AND output maps and a nonuniform target; a norm alone can be
invariant under an erroneous permutation. Select dimensions crossing the
backend's distribution block boundaries and record actual remote data movement.
Multiple MPI processes alone do not establish distributed tensor coverage.

Compare original package primal, prepared primal and gradients. Check every
small-fixture gradient against an independent oracle plus fresh-primal finite
differences through the native package and the adapter. Exercise requested
partial inputs, zero coefficients, repeated baselines, non-root seeds, reordered
communicators, saved-operand mutation, aliases, invalid extents and live tapes.
State rejected/untested cases such as empty local ranks, general aliasing,
complex conventions, factorization and GPU separately.

A fixed real prepared contraction does not establish factorization, truncation,
higher derivatives, a general C++ frontend or a Julia runtime feature. Promote
reusable mathematical laws to Core specs and ABI requirements to the binding.
Keep application-specific results in the integration workspace. Update general
guidance from demonstrated failures without making their details universal.
