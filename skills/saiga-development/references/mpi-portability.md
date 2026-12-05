# Adapting AD to another MPI decomposition

Use when the target's decomposition, ownership, collectives or execution schedule
differs from an existing example. This is a decision procedure, not a runtime
claim for every pattern below. Read `spec/010-kernel-boundary.md`,
`spec/050-communication-adjoint.md`, `spec/060-resource-lifecycle.md` and
`spec/070-application-integration.md` in the located checkout. The optional
`implementations/mpi-complex-linalg/README.md` is one bounded block-cyclic example;
its BLACS grid, compact buffers and nonempty-rank restriction are not universal
SAIGA requirements. No application-wide IR or handwritten application pullback
is required merely because the decomposition changes.

## 1. Identify what changed

Separate three changes; a target can combine them:

- **MPI provider or language ABI:** same logical distribution, different MPI
  implementation, integer/datatype representation, compiler or language binding.
  Rebuild against compatible providers and verify handles, datatypes, thread
  requirements and rule ABI. Do not mix providers in one process. Mathematical
  adjoints can stay the same; rerun actual binding and MPI composition tests.
- **Ownership or numerical parallelization:** row/column blocks, block-cyclic,
  ghosts, replicated parameters, independent batches, hierarchical subgroups or
  dynamic repartitioning. Re-establish the maps and gradient assembly below.
- **Execution schedule:** blocking versus overlapping requests, task order,
  GPU buffers or communication-avoiding algorithms. Preserve completion and
  saved-state semantics; a tested blocking rule does not certify these paths.

Inspect the executed build-selected path and calls, including packing and local
uses before/after collectives. Record, at the relevant operation boundaries:

```text
logical numerical inputs/outputs and requested parameter dependence
actual communicator membership, rank/owner map and any subgroup relationship
partitioned / replicated / independent rank-local role for each value
local layout, wire order, counts and map between logical and storage indices
copy / accumulation / weighted transform / reduction and destination mutation
logical loss, normalization, final seed and replicated-gradient assembly point
saved values, completion dependencies and resource lifetime through reverse
implemented checks, caller preconditions, unsupported cases and test evidence
```

Equal shapes or communicator sizes do not identify ownership. Communicator
duplication preserves rank order; translate requested roots into the actual
communicator. A value replicated inside one subgroup can be partitioned across
another: record the scope of each replication and reduction. Numerical equality
on different ranks alone does not make their variables one shared parameter.

## 2. Select the smallest reusable AD boundary

Keep ordinary visible local computation with the AD backend. Reuse a primitive
rule only when its mathematical map, supported domain, mutation, representation
and ownership assumptions match. Choose among:

- Adapt storage/packing to an existing supported communication rule.
- Give a fixed redistribution its own tangent/pullback, then compose it with
  existing local or distributed numerical rules.
- For an opaque distributed numerical kernel, implement an operation-level
  JVP/VJP using that backend's distributed kernels. Keep its native primal and
  compare against the original entry point. The reverse communication schedule
  may differ from the primal library's internal schedule if it implements the
  same adjoint with correct ownership, numerical accuracy and mutation semantics.

Do not gather a production matrix to one rank just to reuse a serial rule without
making that an explicit algorithm/memory tradeoff. A small gathered serial oracle
is useful for tests and does not justify such a production implementation.

For an operator callback `Y=A(theta)X`, specify distributed input/output layouts
as well as its mathematical action. `A^H(G)` gives the X pullback for fixed theta;
it does **not** supply the theta/captured-field pullback. Differentiate active
captures through the callable or an explicit primitive rule, including their
required local-to-global gradient assembly. Apply the same audit to the adjoint
callback. Fixed topology does not make captured numerical fields constant.

## 3. Derive transport from the numerical map

For a fixed pure route, write `y=P x`; the JVP is `dy=P dx`, and reverse adds
`P^T bar_y` to the source cotangent. Duplication and many-to-one maps require
sums, not an inverse permutation. For fixed complex-linear weights use `P^H`
under `Re(sum(conj(g) dx))`; a pure copy introduces no conjugation. Conjugating
or other real-linear transforms need their actual real adjoint. Active weights
also need their own derivatives; do not freeze them as transport metadata.

The following are mathematical implementation choices for fixed intracommunicator
maps and SUM reductions, not a list of globally registered MPI derivatives:

| Forward numerical map | Required reverse contribution / possible transport |
| --- | --- |
| Root value broadcast to consumers | Sum all consumer contributions into the root input; reduce-SUM |
| Partitioned pieces gathered at root | Scatter the corresponding root-output cotangent pieces to input owners |
| Root pieces scattered to owners | Gather the owner-output cotangents into their root-input positions |
| Partitioned pieces allgathered | Sum each piece's cotangents across consumers and return to its owner; reduce-scatter-SUM with matching partitions |
| Rank contributions reduced by SUM to root | Send the root-output cotangent to every contributing input rank; broadcast |
| Rank contributions allreduced by SUM | Sum all rank-local output cotangents, distribute that sum to each input rank |
| Full contribution vectors reduced and scattered by SUM | Allgather the partitioned output cotangents for each contributing full input |
| Packed Alltoallv / point-to-point redistribution | Transpose the recorded pack/receive/scatter map; reverse message routes and add at source positions |
| Owner-to-ghost halo copy | Sum all ghost-use cotangents back to the owner, including repeated neighbors |

Account for the program's SUM-versus-mean normalization at its actual location.
A product, min/max, custom reduction or weighted interpolation is not covered by
SUM's rule; derive its derivative, required saved values and nonsmooth policy.

For overwrite `y_new=P x`, consume the overwritten destination's cotangent.
For accumulate `y_new=y_old+P x`, retain its contribution to `y_old`. The table
describes logical input/output versions; in-place buffers, root-buffer reuse,
derived MPI datatypes and aliases need an explicit storage/version mapping.
Never clear a root input's existing gradient just because the root also holds an
output copy. For Alltoallv include within-message ordering, nonuniform counts,
zero-count peers and repeated source/destination positions, not just peer ranks.

## 4. Choose assembly from the actual decomposition

These examples specify required behavior, not additional implemented backends.

**Row-partitioned product.** With `A_i` owning rows, replicated X and
`Y_i=A_i X`, each rank computes its local `bar_A_i += bar_Y_i X^H` and
`delta_X_i=A_i^H bar_Y_i`. Assemble `sum_i delta_X_i` for the one logical X.
If X was produced by a differentiated broadcast, that broadcast's pullback
already performs this assembly; do not sum the same contribution twice.

**Column-partitioned product.** With `A=[A_0 ... A_p]` and matching row pieces
`X_i`, form `Z_i=A_i X_i` and reduce the partial results. First reverse the
actual reduction: root Reduce-SUM and replicated Allreduce-SUM have different
output-use maps. Then each owner computes `bar_A_i += bar_Z_i X_i^H` and
`bar_X_i += A_i^H bar_Z_i`. A row-partitioned pullback cannot be copied unchanged.

**Independent samples/batches.** If `L=sum_i w_i L_i(theta)`, assemble only new
shared-parameter gradient contributions, including the actual weights. Sample
inputs and independent per-rank parameters retain their own cotangents. If ranks
instead represent independent objectives with independent parameters, no global
parameter sum is implied. Distinguish global means from unweighted averages of
unequal rank-local means. Use subgroup collectives only over the ranks sharing
the logical parameter, with each replica counted once.

**Halo or irregular sparse ownership.** Preserve the application's owner and
neighbor maps; the block-cyclic example is not a suitable field adapter. Reverse
adds every remote read's contribution to its owner. Treat boundary transforms,
partial halo validity and local contributions separately. Empty local ranks may
be valid here even though a particular dense companion rejects them.

**Different distributed factorization.** Mathematical QR/SVD rules can be reused
only with compatible factors, gauge, rank/gap domain and distributed operations.
A tree QR can use a suitable whole-factorization rule or differentiate the tree;
the latter must preserve intermediate R sensitivities, merge order and saved
factors. A Q-only local rule does not establish an R-output rule. Redistribution
of factors needs its own validated adjoint. Report replicated small-core storage,
communication volume and peak memory rather than assuming scalability.

For replicated inputs, add `baseline + sum(new_deltas)` once at the specified
assembly boundary; never reduce `baseline + local_delta`. Final objective seeds
are separate: one logical replicated objective gets one logical seed, whereas
independent local objectives receive the seeds dictated by the intended loss.
Do not alter an intermediate collective's pullback to repair a final seed error.

## 5. Retain the executed route and completion dependencies

Keep fixed metadata or a saved route version through reverse. A partition change
between steps can be an explicit differentiable redistribution with a recorded
route; a rank/index decision itself is discrete. State whether the derivative
conditions on the executed decisions. At a changing decision boundary, ordinary
pathwise AD need not give a smooth global derivative; do not freeze requested
numerical dependence merely to make a route reusable.

For nonblocking communication, specify when received values become readable,
when send/receive buffers can be reused and when request resources can be freed.
Reverse follows data dependencies, not a blind reversal of MPI call names.
Record actual matches when wildcard receives or completion order affect the map.
A supported completed-exchange boundary can be a first implementation if it
preserves the requested map; report any loss of overlap. Otherwise implement and
test outstanding-request/buffer lifetimes before claiming asynchronous support.
A barrier alone is not a substitute for completing outstanding requests.

Keep collective order compatible under partial activity and zero tangents.
Audit container pullbacks as well as individual field rules. A rank with zero
locally owned entries may still need to enter collective redistribution during
gradient accumulation. Do not guard that participation with local element count
or local gradient magnitude. Distinguish a globally uninitialized container slot
from an initialized distributed field with an empty local partition, using the
adapter's declared metadata. Test container copies, assignments and resizing
inside the differentiated composition with empty ranks and non-root output seeds;
a standalone collective test does not exercise that traversal.
Coordinate supported shape/metadata failures before numerical traffic. This
preflight cannot repair a schedule mismatch, arbitrary exception or MPI failure.
Save nonlinear operands separately from communication resources; a live plan
does not preserve overwritten input values. Recompute only with reproducible
inputs, routes and random samples.

## 6. Validate each new implementation, then promote only its tested scope

Use all three independent checks from the development skill: labelled intended
maps, real-inner-product JVP/VJP consistency, and complete composition against an
independent serial/original-primal reference plus finite differences. A norm or
an adjoint identity alone can hide matching permutation mistakes.

Change decompositions while preserving the **same logical input and sample**.
For randomized methods, replay actual sampled values or generate by stable global
indices; equal rank-local seeds can change the global sketch after repartitioning.
Keep sampled bases active when they depend on the operator. Numerical tolerances
must allow justified reduction-order differences without masking wrong ownership.

Select acceptance cases for the requested pattern: unequal local sizes, dimensions
crossing distribution blocks, zero-count peers, empty ranks if supported,
reordered/subset communicators, repeated ghost consumers, rank-dependent uses of
replicated intermediates, nonunit non-root seeds, partial activity, imaginary
directions, old destination sensitivity, repeated nonzero baselines, operand
mutation and live-resource refusal. For async paths, vary completion order and
exercise real overlap and buffer reuse. Run actual AD in each requested language;
shared formulas and simulated-rank tests do not establish MPI/backend support.

Report the adapter/kernel changes, actual process counts and owner maps, remaining
preconditions, correctness evidence and separately measured performance. Link the
block-cyclic companion as one implementation example and retain its limitations.
Adding this procedure to the skill does not implement all the patterns above.

## 7. Establish a useful scaling workload before benchmarking AD

When asked to demonstrate MPI acceleration, first measure an existing application
calculation with its native executable. A small correctness fixture need not
scale. Prefer a documented input and record any changes in physical parameters,
tensor dimensions, precision or stopping criteria. Save a single logical input
state and reload/redistribute it for each process count; independently prepared
states can change work, branches and iteration counts.

Audit checkpoint contents and save order. A saved physical state does not imply
that its auxiliary environment has been computed or is current. Rebuild invalid
caches before comparison, and preserve their active dependence when they belong
to the differentiated map.

Keep two comparisons separate: native application strong scaling, and the same
scalar calculation with versus without its derivative. A native executable may
measure additional observables or include preparation/I/O. Do not use that time
as the denominator of an AD overhead ratio for a narrower driver. Report
end-to-end AD time, extra reverse/response cost, initialization and any recomputed
forward operations. Match the mathematical map and requested accuracy, not merely
array sizes. A finite trajectory and an implicit solution response require
separate labels even if their energies agree.

Fix BLAS/OpenMP threads and process placement, record the process grid, use
maximum-rank elapsed time, warm up, retain individual samples and report spread.
Do not overlap numerical benchmarks. Separate input preparation and correctness
checks from timed regions. Validate the complete declared process-count matrix,
including full gradients in a common logical ordering, before reporting speedup.
Report replicated factor cores and Krylov vectors as potential scaling limits;
distributed primal kernels alone do not establish scalable derivative memory.

Declare the expected language/decomposition test matrix before parsing logs.
Missing runs must fail validation; iterating over whichever log files happen to
exist can incorrectly certify an incomplete suite. Verify recorded rank counts,
communicator cases, completion markers and finite results, and distinguish fresh
executions from rechecking historical evidence.
