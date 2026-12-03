# C++ / Enzyme guidance for native distributed operations

Status: language/backend integration guidance, not an included tensor runtime
or certification of a particular application. Read `010`, `020`, `050`, `060`,
`070` and the [distributed contraction profile](../profiles/distributed-tensor-contraction-v0.md).

## Numerical visibility and operation boundaries

Make the selected numerical bodies visible to the AD backend as compatible
LLVM IR, or supply an appropriate derivative interface for opaque primitives.
Distinguish a source-level C++ object API from a prepared composition of native
operations. If a prepared boundary is required, compare both primal paths and
record introduced copies, scratch, initialization and ownership assumptions.
A passing prepared composition does not establish direct object-API support.

Keep handwritten rules at the unsupported primitive boundary: redistribution,
matrix products or reductions, for example. Do not mark active external calls
inactive or replace an entire loss derivative to conceal a representation error.
For a native distributed-BLAS claim, verify the actual called backend in primal
and reverse; using a local replacement does not establish distributed support.

Record frontend, LLVM, backend revision, ABI and pass/link order. Check that
custom-rule registration is consumed by the actual pass pipeline; linking
registration globals alone does not prove that the intended rule executes.
Retain a minimal versioned reproducer independently of application-specific code.

## Establish the rule ABI rather than assuming it

Inspect generated IR or minimal probes for argument order, duplicated slots,
activity representation, return/tape layout and calling conventions. Integer
handles may have duplicated rule slots even when mathematically constant.
A constant pointer may be represented by a null shadow or a shadow equal to
primal, depending on the backend. Neither convention is universal.

Reject active primal/shadow overlap in the checked driver before interpreting a
backend-specific constant sentinel. Otherwise invalid active aliases can become
silently inactive, or a constant input can be overwritten as if it were a gradient.
Check requested partial activity, repeated calls and constant-input preservation;
a correct first selected derivative alone cannot detect every corruption.

Empty buffers may share null pointers despite different logical roles. Define an
unambiguous activity representation or reject that case explicitly. Zero messages
to a peer are a separate condition from empty local numerical storage.

## Distributed state and accumulation

Separate numerical arrays/cotangents from fixed layouts, descriptors, handles,
communicators and library contexts. Check extents, strides, ownership and map
identity; equal sizes do not prove correct operation wiring. A copied native
scratch tensor is not a borrowed zero-copy view.

All ranks must execute compatible collective schedules, including for partial
activity and zero coefficients. Perform compatible validation collectively before
entering numerical communication. This is not fault recovery for runtime,
allocation or transport failures.

Initialize intermediate shadows according to overwrite semantics. Accumulate
into requested input cotangents. Assemble a replicated coefficient's new local
contributions first, then add its completed baseline once. Keep the logical
final seed separate from collective pullbacks, including intermediate collectives
whose results are consumed on multiple ranks.

## Saved values, resources and evidence

Retain immutable route metadata, matrix descriptors and borrowed communicators
through reverse. Nonlinear rules additionally save or reconstruct the numerical
operands they need; an operation lease alone does not preserve input values.
Test mutation of caller operands and reuse of native primal scratch between
augmented forward and reverse.

Specify explicit close, live-tape rejection and idempotence separately from
handle validation, destructor guarantees and distributed error recovery.
The application retains ownership of borrowed communicators and library
contexts. Destroy dependent objects before releasing those resources or MPI.

Require independent labelled maps, transpose identities and complete numerical
composition checks. Test all supported activity choices, seeds, baselines,
nonidentity output maps, reordered communicators, finite values and rejection
before mutation. Use shapes that cause actual remote movement. A compilation
timeout is inconclusive: preserve the probe and rerun acceptance if it later
succeeds. These requirements do not themselves establish GPU, complex-tensor,
factorization, higher-derivative or asynchronous support.

## Optional complex product, QR and SVD rules

The [shared companion](../../implementations/complex-linalg/README.md) provides opt-in first-order forward and reverse
Enzyme boundaries backed by shared complex128 mathematical kernels. Its supported
slice is compact serial CPU storage, Q-only full-column-rank QR, and positive
simple-spectrum thin SVD for phase-invariant losses. It specifies saved-state
ownership, input-gradient accumulation and output-seed consumption. Run its
language-specific tests; common formulas alone do not establish binding/ABI
correctness. This is separate from the real square spectral-factor profile and
does not certify arbitrary tensor objects, distributed factorizations or AD2.


The separate [MPI complex companion](../../implementations/mpi-complex-linalg/README.md)
implements a bounded block-cyclic complex128 subset with actual ScaLAPACK
products, Q-only QR, thin SVD and physical adjoints. Its C++/Flang LLVM rules and
Julia rules are explicitly opt-in. It tests 1/2/4 ranks, partial reverse activity,
replicated singular-value seeds and a matrix-free RSVD composition. Small square
factor cores are replicated; this is not a claim of arbitrary tensor layout,
empty-rank, arbitrary forward Const-pointer adaptation or package-wide support.
See its exact ABI, type annotations, setup/close and saved-state preconditions.
