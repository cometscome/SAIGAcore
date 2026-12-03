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

## Validate the backend ABI, including partial activity

Inspect generated IR or a minimal rule probe for the exact pinned backend.
Rule signatures may duplicate integer handles as well as pointers. Constant
pointer arguments may arrive with shadow equal to primal rather than null.
Establish the convention for the selected backend; do not assume a universal
null/alias rule.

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
