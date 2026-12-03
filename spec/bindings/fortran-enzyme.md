# Fortran / Enzyme binding

Status: experimental **serial local-AD binding**, validated with LTK on
2026-12-03. This is not a Fortran implementation of SAIGA's MPI runtime or
collective driver. The language-neutral contracts remain in [010](../010-kernel-boundary.md),
[020](../020-opaque-application-contract.md), [050](../050-communication-adjoint.md)
and [070](../070-application-integration.md).

## Supported experimental slice

The [LTK experiment](../../examples/ltk-fortran-enzyme/README.md) calls unchanged
application code through `gauge_action(u,beta)`. The wrapper constructs the
Wilson scalar loss from `meas1(u,plaq)`; Enzyme differentiates the actual LTK
matrix products, conjugations, shifts and serial periodic wing updates.
No hand-derived force, application pullback or communication derivative is
installed. LTK's analytic HMC force is not used as an implementation or oracle.

The application retains its `g_field0` / `g_field1` types and numerical source.
The bridge and test driver import Enzyme; the application does not. The bridge
uses the ordinary-function path, without Region Programs or footprints.

| Concern | Tested representation |
|---|---|
| Objective | One real(8) scalar, unit reverse seed, one process |
| Activity | All numerical link entries of `u` active; `beta` fixed |
| Input / mutation | Owned entries preserved; `meas1` overwrites periodic ghosts |
| Cotangent | Distinct `g_field0(4)` storage, real/imaginary components as in C-COMPLEX-COPY |
| Metadata | Integer parity/direction and compile-time geometry, not cotangents |
| Local workspace | Original LTK temporaries; Enzyme owns their derivative/tape requirements |
| ABI | Same-compiler Fortran calls, explicit-shape arrays, fixed-size SEQUENCE records |
| Compiler | Flang/LLVM 21.1.8; Enzyme commit `6d31bfedec0202322bb29e7f3130817680bac66c` |
| Pipeline | Flang `-O1 -flto`, `llvm-link`, checked type metadata, Enzyme pass, final `-O2` link |

Only the shapes, inputs and activities in the evidence are validated. Dynamic
descriptors, allocatable/pointer **components**, assumed-shape AD entry points,
polymorphism, active coefficients, overlapping storage, GPU, MPI, higher
derivatives and full HMC differentiation are outside this slice. Allocatable
containers in the *test driver* do not establish AD support for allocatable
components: the differentiated callee receives the ordinary explicit-shape
record array.

## Binding obligations

### F-VISIBILITY: make the numerical call graph visible

A native binary or shared-library call is not automatically differentiable.
Compile the relevant Fortran units to compatible LLVM IR and combine them before
the Enzyme pass, or supply supported rules at actual opaque boundaries. Merely
calling a gfortran-built library from another language does not satisfy this.

The experiment compiles the pinned LTK module, `su3`, random-library link
dependency, serial boundary file and `meas1` separately, then links their
bitcode with the bridge and driver. Random generation is not in the AD call
graph. Backend choices belong to this binding, not SAIGA Core. `-O1` here is a
versioned prerequisite for the audited lowering; it is not a universal
requirement for Fortran or Enzyme.

### F-ABI: preserve representation across the derivative boundary

Fortran arguments are normally passed by reference. Function results and
array descriptors can introduce hidden arguments. Use interfaces and module
files from the same toolchain and record kinds, lower bounds, extents,
contiguity and record layout. Do not assume `.mod` portability between compilers.

The tested LTK records contain `COMPLEX*16` arrays and two default integers.
Their LLVM representation is audited as double pairs and i32 metadata.
`SEQUENCE` is not a C-interoperability declaration. This experiment neither
casts the record to a C struct nor exports a `bind(C)` interface. A future
C/Julia bridge must define its own interoperable ABI, ownership and lifetime;
do not infer one from the native Fortran result.

Passing a noncontiguous section can create a temporary and copy-back. A future
view/descriptor binding must prove primal and shadow index/alias correspondence
and lifetime under [070](../070-application-integration.md). Equal shape alone
does not establish that correspondence. The current fixture passes complete,
contiguous record arrays.

### F-TYPES: restore truthful types, never remove numerical activity

The tested default Flang-21/Enzyme pipeline **fails** on unchanged LTK:
`gshift1`'s integer `1 - parity` is treated as an unknown active operation.
The raw diagnostic is retained and executable. The successful pipeline and its
failure reproducer are versioned together rather than treating a local compiler
workaround as a language-wide requirement.

The successful workaround is a narrow LLVM **type-metadata** bridge. For the
pinned sources and `-O1` lowering, it attaches `enzyme_truetype` Integer metadata
to scalar i32 memory accesses and Float@double metadata to scalar double
accesses in the two AD entry points' reachable call graph. No instruction,
numerical formula, activity selection or derivative is replaced. Bit-copy
operations remain differentiated by Enzyme. This is a backend integration
dependency on Enzyme's internal metadata format, not a new SAIGA annotation
language or a generic Fortran compiler pass.

Why the restriction matters: an LLVM integer can hold floating-point bits.
Blindly declaring all integer-typed memory inactive is invalid. The fixture
pins and checks original source bytes, checks the compiler revision, audits
the reachable graph and rejects bitcasts, pointer/integer reinterpretation,
indirect/opaque calls, vector accesses and unaudited integer load/store widths.
The audited LTK source contains only complex-double numerical storage and
integer metadata in this path. This combination is bounded evidence, not a
proof for arbitrary LLVM IR. Compiler/source changes require a fresh audit and
the same numerical tests. Unsupported lowering must fail explicitly.

The metadata fix does not create a handwritten derivative, mark the halo
inactive, activate constant inputs, or require runtime-activity detection.
Separate first-party type information emitted by a future frontend would be
preferable; successful native lowering should replace this workaround when
the raw compatibility test starts passing.

### F-STATE: separate numerical shadows from metadata and hidden state

Initialize numerical cotangents separately from metadata. For a fresh scalar
gradient, set all numerical shadow entries to zero. For accumulation, retain
the completed **owned** gradient baseline while setting output-ghost seeds to
zero. Nonzero ghost shadows would seed extra uses of the overwritten output;
they are not an unrelated baseline that can be preserved unchanged.

The test uses two reverse calls and verifies `baseline + 2*gradient`, zero old
ghost sensitivity, and unchanged owned primal entries and primal metadata.
It does not assert that AD-generated shadow metadata is a valid application
field. A future communication adapter must borrow the primal metadata and
alias the actual shadow numerical storage if reconstruction is needed, per
I-SHADOW. It must not duplicate numerical accumulation.

Fortran `intent(in/out/inout)` describes permitted definition/use; it does not
specify activity, output seeds, distributed ownership, or cotangent zeroing.
In particular, `intent(out)` on a workspace is not an instruction to make its
shadow inactive.

LTK's HMC entry uses `COMMON /config/`, but the selected `meas1` path accepts
`u` explicitly. This avoids differentiating hidden global state. A future
COMMON/SAVE/module-state integration must account for every active storage
location and its shadow, cross-call mutation and reentrancy. Merely marking
global data constant would change the requested derivative.

### F-BOUNDARY: preserve the whole map consumed by the objective

In the serial LTK path, `set_wing_g2` is ordinary copy code, differentiated by
Enzyme. Its x, y, z, t updates progressively fill a complete periodic halo,
including corners. The test checks labelled destinations, the independently
specified transpose, and the real inner-product law. Reverse adds ghost
contributions to their true owners and consumes overwritten ghost cotangents.
There is no custom halo pullback in this experiment.

For an MPI extension, introduce prepared communication operations with the
same semantics and reverse their epochs in reverse order. LTK's MPI variants
use an x-y rank convention different from the current Julia Cartesian profile
and include previously filled wings in later transfers. The current Julia
face-only profile cannot be assumed to implement that full map. Specify rank
mapping, staging/regions, complex wire order, buffer/communicator ownership,
output seeds and lifetime, then run the three independent checks in `050`.
Neither this serial result nor the presence of `WithMPI` files establishes MPI
support. Interoperability between MPI modules/handles must also be explicit.

## Evidence and conformance boundary

The [serial Wilson profile](../profiles/wilson-gauge-serial-v0.md) states the
mathematical and numerical obligations independently of compiler details.
The [example results](../../examples/ltk-fortran-enzyme/README.md) record exact
commands, revisions, source hashes, shapes, tolerances, errors and failures.

The existing Julia regressions are separate; they were not rerun merely to add
this binding document. No existing Julia runtime or communication code changed.
No memory/performance claim is made: local AD can allocate tape, temporary
arrays and shadows even when the original function mutates its halos in place.
