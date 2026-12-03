# Fortran automatic differentiation

Use this guidance for a Fortran application integration. Resolve all repository
paths from the SAIGA checkout located by SKILL.md. Read
`spec/bindings/fortran.md` first and, when using Enzyme,
`spec/bindings/fortran-enzyme.md`. No application-specific source is required
to understand these contracts. Version pins and failure reproducers belong
with the experiment that demonstrates them, not in universal skill rules.

## Establish the intended calculation

Read the selected build path and actual routines before choosing the derivative
boundary. Identify the equation, fixed sources, requested fields/parameters,
normalization, adjoint ordering, hidden state and mutation. Check an independent
primal when semantics are uncertain; AD and finite differences can agree for
the wrong function. Separate compiling/running the application, a minimal AD
probe and differentiation of the real numerical call graph.

For a fixed-source inverse quadratic action, read
`spec/profiles/inverse-quadratic-action-v0.md`. The common fermion example is
language-independent: a justified implicit rule excludes solver iterations,
while AD still differentiates the operator. Preserve the true action separately
from the derivative-only bilinear. Keep active coefficients and caches visible,
check true residuals before accumulation, and do not generalize the shortcut to
arbitrary solve outputs or higher derivatives.

## Inspect Fortran representation

Check numerical kinds and implicit typing, ABI/module compatibility, lower
bounds, component order, descriptors, aliases and storage lifetimes. INTENT is
not an activity annotation. Mixed records require separate treatment of numerical
cotangents, fixed metadata and resources. A successful explicit-shape example
does not certify allocatable/pointer components or noncontiguous sections.

Account for COMMON/SAVE/module state and runtime allocation/assignment calls.
Prefer small boundary/representation changes that preserve numerical arithmetic
when the backend needs them. Prove primal equivalence and disclose source changes
and copies. For an intended in-place alias, use a valid interface rather than
assuming the legacy alias is legal. Never discard a reachable error path.

If compiler type information is insufficient, audit the actual lowered graph
before considering a scoped metadata bridge. Reject unsupported lowering and
verify that removing metadata recovers the original numerical IR. Do not infer
inactivity from LLVM integer accesses or silence failures with Const. A prior
workaround is evidence to investigate, not a required transformation for a new
compiler or unrelated application.

## Validate the requested derivative

Test field-only, coefficient-only and joint activity when requested. At zero
coefficient, preserve its derivative path even if the primal term vanishes.
Rebuild active caches in AD or provide a correct cache derivative; refresh native
primal caches for every perturbed evaluation too. Distinguish the derivative of
a legacy cutoff from a deliberately chosen smooth family and document semantic
changes separately from compiler adaptations.

Use independent primal/adjoint checks and complete-action finite differences
with the same fixed sources and fresh solves. Exercise nonunit seeds, scalar
and field baselines, repeat calls, overwrites and saved-state preservation.
For HMC, validate force conventions, H=K+S step-size behavior, reversal and paired
trajectories. Keep this application-specific acceptance work out of unrelated
kernel requirements. Match accuracy, warmup and allocator policy for timings.

Large aggregates or shadow initialization can cause compiler/resource problems;
explicit active workspace arguments may help, but require fresh correctness and
size tests. Report copies, persistent storage, stack, heap and tape separately.
No CG tape does not imply low-memory operator reverse.

When the operator uses MPI or another transport, additionally follow
`spec/050-communication-adjoint.md` and `spec/060-resource-lifecycle.md` for its
actual maps, seed semantics and resource lifetime. Serial success and compatible
linking are not distributed conformance. Distinguish backend capability, a
binding remedy, contract coverage and implemented runtime support in the result.

## Additional CCS binding work

For the bounded CCS Clover implementation, read
`spec/profiles/ccsqcd-fermion-mpi-v0.md` and `examples/ccsqcd-enzyme/README.md`.
Its direct-owner corner routes differ from a staged wing exchange; do not impose
its transport algorithm or rank convention on other applications. Preserve the
same map, overwrite/add semantics and immutable plan lifetime through reverse.
Use component blocks to avoid redundant scalar route metadata where storage is
contiguous. Reused buffers do not remove AD tape or native solver workspaces.

Check compiler interoperability separately from mathematical communication:
Fortran `.mod` files are compiler-specific, and a successful C/Fortran link is
not enough to establish MPI ABI compatibility. Record any module/header import
adaptation, retain the original numerical calls, and validate actual distributed
solves and halos against an independent primal. When custom LLVM rules are
linked separately, verify the compiler pass that consumes registration globals
actually runs. Keep its exact name/order and failing reproducer in the binding;
never mark active communication inactive to bypass missing registration.

With a replicated active scalar and a sum of local losses, distinguish the
logical output seed, local new gradient contribution and completed caller
baseline. Reduce only new contributions, then add the baseline once. Exercise
nonzero baselines and nonunit seeds across several decompositions; a matching
zero-baseline result alone misses process-count multiplication. Static activity
must yield compatible communication schedules on all ranks. Retain plan leases
through reverse and reject closure while leases exist.

## MPI timing and scaling claims

For strong scaling, keep global inputs, parameters, accuracy requirements and
output semantics identical across decompositions. Verify numerical results and
solver iterations before comparing timings. Use coordinated timing boundaries
and the maximum participating-rank wall time. Separate warmed execution from
compilation, process startup, plan construction and validation; disclose any
diagnostic-output suppression and verify the remaining numerical source.

Record rank/thread counts, actual CPU binding, allocator policy and shared-host
limitations. Repeat measurements across fresh launches and report dispersion,
speedup and parallel efficiency. Distinguish reverse on saved solutions from
the complete action-plus-gradient path including solves and residual acceptance.
Measure communication separately when useful, but do not infer total solver
communication from a different operator's halo path. Keep measured lattice sizes
and single-host versus multi-node scope explicit; correct MPI execution alone
does not establish acceleration.
