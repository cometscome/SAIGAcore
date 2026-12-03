# Julia / Enzyme binding

Status: current implementation notes; not the language-independent contract.

The normative concepts are in [010](../010-kernel-boundary.md). This document
maps them onto the tested Julia API. Other language bindings need not reproduce
these type names, annotations or compiler settings.

The default SAIGA boundary separates five independent concerns:

1. Enzyme annotations (`Const`, `Active`, `Duplicated`) select local AD activity.
2. SAIGA ownership (`partitioned`, `replicated`, `local_argument`) selects where
   cotangents are assembled.
3. SAIGA roles distinguish requested inputs, workspaces, and prepared operations.
4. A field adapter defines storage and bulk cotangent movement for a custom type.
5. Prepared semantic operations define a distributed map and its transpose.

Ordinary application formulas remain ordinary Julia/C++/Fortran code. The
default Julia path sends them directly to Enzyme and defines custom rules for
semantic distributed operations such as `exchange!` and `global_sum`. Optional
backend packages may also supply rules for unsupported external numerical
calls; the complex BLAS companion is described below.

```julia
runtime = SAIGA.prepare(MPI.COMM_WORLD)
plans = (
    halo = SAIGA.prepare(
        runtime,
        SAIGA.PeriodicHalo1D(update=SAIGA.OverwriteDestination()),
    ),
    objective_sum = SAIGA.prepare(runtime, SAIGA.AllreduceSum()),
)
operations = (
    exchange = SAIGA.ExchangeOperation(plans.halo),
    reduce = SAIGA.AllreduceSumOperation(plans.objective_sum),
)

objective_output = SAIGA.output(
    Enzyme.Active,
    SAIGA.SingleReplicated(; seed_rank=0),
)

function objective!(operations, work, input, alpha)
    make_work!(work, input, alpha)
    operations.exchange(work)
    return operations.reduce(local_objective(work))
end

gradients, value = SAIGA.autodiff(
    runtime,
    objective!,
    objective_output,
    SAIGA.local_argument(Enzyme.Const(operations)),
    SAIGA.workspace(Enzyme.Duplicated(work, dwork)),
    SAIGA.partitioned(Enzyme.Duplicated(input, dinput)),
    SAIGA.replicated(Enzyme.Active(alpha)),
)
```

An all-reduce and the final application output have different contracts. The
transpose of `AllreduceSum` sums every cotangent of its replicated result. The
`SingleReplicated` output descriptor independently selects one rank on which
the final unit seed enters the reverse pass. Therefore an all-reduce may be
used in the middle of an application without discarding non-root uses.

The application imports neither SAIGA nor its AD/MPI backends. The integration
layer injects typed callable capabilities. Their Enzyme rules delegate to the
same primitive rules used by the low-level API. Capabilities borrow plans;
the integration layer retains and closes those plans after reverse completes.

For a new field type, an adapter supplies:

```text
shadow_like / zero_shadow!
communication_shadow (optional; defaults to the provided shadow)
communication_buffer
pack_owned / unpack_ghost_copy
unpack_ghost_add (only when accumulate destinations are supported)
pack_ghost_shadow / unpack_owned_add / clear_ghost_shadow
```

The adapter contains no numerical formula, MPI call, or Enzyme rule. The
application contains no reverse MPI implementation.

`communication_shadow(adapter, primal, shadow)` is needed only if the AD
backend's internal cotangent object does not retain usable fixed metadata.
It returns a communication view borrowing fixed primal metadata and aliasing
the shadow's mutable numerical storage. It neither copies a full field nor
resets cotangents. Transfer coefficients/topology are fixed in this profile;
this hook does not differentiate scalar metadata or active boundary phases.
The Enzyme communication rules accept an internally selected `MixedDuplicated`
as well as `Duplicated`/`DuplicatedNoNeed`. This does not extend the driver's
top-level annotation API or replicated custom-structure assembly support.

The precise view, initialization and borrowing obligations are in
[070](../070-application-integration.md). In particular, `shadow_like` need not
zero storage; `zero_shadow!` clears cotangents, not fixed metadata or resources.
Shape compatibility alone does not establish that a field matches a plan's
ownership map. These are integration obligations, not additional local
derivative formulas the application must supply.

The 2D Cartesian profile additionally requires `owned_shape` and
`component_shape` (empty tuple for a scalar). The component wire order is in
`050`; applications may keep any supported physical layout. This profile
metadata is not a universal requirement for all future SAIGA operations.

The destination update is part of the prepared transfer contract. For
`OverwriteDestination`, reverse clears the consumed ghost cotangent. For
`AccumulateDestination`, the original ghost is an input to `g += received`, so
reverse retains its cotangent. The route transpose adds to owners in both
cases.

MPI runtimes own a duplicated communicator by default. Prepared operations own
their tags and reusable communication buffers and must be closed before a
strict runtime is closed.

The original `SAIGAPlan`/`AbstractKernelRule` construction is retained only as
a single-process conformance oracle. Its activity wrappers and hand-written
kernel pullback are not part of the public v0.1 API.

## Optional local runtime activity

The explicit-output Julia driver accepts `runtime_activity=true` to pass
Enzyme's runtime activity mode to local differentiation. The default remains
false. This is a backend execution setting, not a change to which derivatives
the user requested. The setting must agree across ranks and is checked as part
of the collective driver signature.

The initial supported slice permits local active/constant wrapper construction
but not runtime-inactive or partially aliased communication fields. At each
exchange, all ranks must receive either an explicit `Const` field or an active
field with disjoint numerical primal/shadow storage. In this mode the optional
adapter method `communication_storage_disjoint(adapter, primal, shadow)` must
verify that disjointness; its default is false. It is evaluated after any
`communication_shadow` reconstruction. Fixed read-only metadata may be shared.
The built-in vector adapter opts in; additional adapters must validate their storage. Static mode does
not require this new hook and retains its existing disjointness prerequisites.

The augmented forward communication rule collectively rejects unsupported
adapters, aliased runtime-inactive storage and rank-varying transfer activity
before modifying the field or posting traffic. It does not infer a partial
activity mask or repair mismatched schedules. Borrowed metadata and storage
mapping still remain fixed through reverse. This is not general alias support.

The generic test
`examples/distributed-primitives-enzyme/test/runtime_activity_mpi_case.jl`
checks active vectors, no primal writes on rejection, and collective setting/
activity mismatches. Runtime checks have a cost; no performance claim follows.

## Fixed-index views

A fixed mathematical map, an AD-inactive argument and a compiler-known value
are different properties. An AD `Const` annotation does not promise that a
tuple is known at compile time. Diagnose view construction and use separately
from contraction and communication. A small call-boundary or inlining change
may let the backend analyze unchanged primal code, but it must be validated
for the selected backend and input activities.

A borrowed view's shadow must alias the corresponding parent shadow, never
primal storage. If writes already accumulate through that alias, a second
constructor reverse scatter would double count. Test nonidentity maps,
partial activity, preexisting gradients and repeated calls. Copied views and
active view parameters need their own semantics.

## Performance diagnostics

Use the [performance decision procedure](../../skills/saiga-development/references/ad-performance.md)
for a measured slowdown. These are Julia/Enzyme investigation techniques, not
additional SAIGA runtime requirements or guarantees of a faster implementation.

Record the Julia environment/manifest, Enzyme and Enzyme_jll versions, loaded
extensions and custom rules, runtime-activity mode, Julia/BLAS thread counts,
and effective native-BLAS versus bitcode-replacement settings. Use separate
processes/environments for conflicting registrations or extension-isolation
comparisons. Check the companion's current configuration procedure rather than
changing global preferences to improve a benchmark.

Warm the exact activity/signature being measured. `@allocated` and
`Profile.Allocs` can locate Julia allocations; their accounting and sampling
coverage need not match, and they do not cover every native `malloc`/`realloc`.
Use CPU sampling with native frames or suitable native instrumentation when
allocator/GC work or external kernels matter. Record profiler settings and
keep instrumented diagnostics separate from uninstrumented timing.

`code_warntype` on a wrapper can rule out some inference problems but does not
explain all tape costs. Likewise, `code_llvm` on an AD caller may show only an
indirect call. Inspect the actual augmented-forward/reverse LLVM modules when
needed; Enzyme versions exposing `Enzyme.Compiler.enzyme_code_llvm` can help,
but this is an internal, version-dependent API whose signature must be checked
against the installed source. Look for cache growth, allocations and frees
along wrapper branches/loops; static callsite counts are not execution counts.

If a constant operand's view/reshape triggers `Enzyme.make_zero`, inspect the
selected rule's shadow requirements and the parent-storage graph it traverses.
The caller's `Const` annotation alone does not explain the internal return
annotation or rule behavior. Compare a supported equivalent operation or
representation without changing requested activity or borrowing writable
shadow storage from primal data.

A possible boundary experiment is a narrowly supported five-argument
`LinearAlgebra.mul!` rule delegating to an existing compatible GEMM rule. It can
avoid differentiating wrapper dispatch and small-matrix branches, but may also
change the primal path; measure both effects and verify primal equivalence.
This example does not register a rule or claim current companion support.
Inspect current implementation/tests, coefficient activities, transpose modes,
strides, aliases and registration conflicts before considering adoption.

In custom-rule experiments, `EnzymeRules.overwritten(config)` can inform saved
operand decisions under the installed backend's contract. Do not drop copies
from that flag alone without establishing validity through reverse, including
mutation through aliases. Direct reverse GEMM accumulation likewise needs
correct complex adjoints, nonzero baselines and disjoint supported storage.
Keep these changes independently measurable and run relevant rule and
composition regressions before promoting a diagnostic variant.

## Optional complex BLAS backend support

[`SAIGAComplexBLAS`](../../implementations/julia-complex-blas/README.md) is an
explicitly loaded companion supplying generic complex GEMM and dotc reverse
rules for the pinned Enzyme version. It is separate from the MPI driver and
Core. Applications retain ordinary LinearAlgebra calls; the integration layer
loads the package. These are handwritten backend rules at external-library
boundaries, not an application-wide pullback or a no-new-rule claim.

The cotangent convention agrees with C-COMPLEX-COPY in `050`. Local BLAS
support does not implement complex communication or tensor redistribution.
See the package README for activities, alias checks, saved-state copies,
backend settings, executable finite-difference tests and unsupported cases.

## Optional complex product, QR and SVD rules

The [Julia companion](../../implementations/julia-complex-linalg/README.md) provides opt-in first-order forward and reverse
Enzyme boundaries backed by shared complex128 mathematical kernels. Its supported
slice is compact serial CPU storage, Q-only full-column-rank QR, and positive
simple-spectrum thin SVD for phase-invariant losses. It specifies saved-state
ownership, input-gradient accumulation and output-seed consumption. Run its
language-specific tests; common formulas alone do not establish binding/ABI
correctness. This is separate from the real square spectral-factor profile and
does not certify arbitrary tensor objects, distributed factorizations or AD2.
