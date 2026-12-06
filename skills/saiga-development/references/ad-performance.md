# Diagnose AD performance and choose rule boundaries

Use this guidance when investigating a measured AD slowdown or memory cost.
It is not a mandatory profiling pass for every integration. Resolve `spec/`
and implementation paths from the SAIGA checkout located by SKILL.md. Read the
relevant language binding for backend-specific tools; for Julia use the
performance section of `spec/bindings/julia-enzyme.md`.

The checks below identify dependencies, measurement pitfalls and acceptance
conditions. They are not a catalogue of demonstrated optimizations. Apply the
skill's two evidence categories: a structural observation can justify an audit,
whereas a claim of benefit needs a correct implementation and matched measurements.
Keep specific untested plans and unsuccessful tuning attempts in integration
records; do not promote them by relabelling them as generic recommendations.

## Avoid whole-field conversions

Preserve large tensors and matrices in their native storage and distribution
across forward, reverse and implicit-response paths. Repacking can consume
memory bandwidth and temporary memory on one rank, and can add redistribution
or whole-field replication under MPI. Check the executed adapter and derivative
rules for flatten/unflatten pairs, dense materialization, transpose copies,
gather/scatter and allreduce of full fields. A matrix-free Jacobian action does
not imply a conversion-free implementation.

Prefer the application's tensor/matrix operations, compatible views and layout
reuse. Check whether a reshape or transpose changes metadata or actually moves
elements; its name alone does not establish zero-copy behavior. Where the native
library requires redistribution for a contraction or factorization, avoid an
additional adapter conversion around it. Reuse buffers only when ownership,
aliasing, mutation and saved-state lifetimes permit it.

Before accepting a necessary conversion, document its boundary and reason,
frequency per evaluation/iteration, local/global element counts, communication
payload and peak temporary memory. Measure the relevant conversion and the
complete derivative at representative sizes and MPI layouts, with unchanged
accuracy. Test logical/physical index correspondence, empty owners, nonidentity
layouts, conjugation and input preservation. Required AD tape copies and small
replicated solver coefficient arrays are distinct from repacking a large field;
neither distinction is a claim that the full computation is allocation-free.

## Establish comparable work

Keep the intended numerical map, requested input activities, output seed,
mutation and accumulation semantics fixed. Record the actual numerical source,
loaded derivative rules, compiler/backend versions, optimization settings,
external-library backend, hardware, threads and process layout. A backend
warning or a library method name does not establish which implementation ran.

Separate two questions:

- **Same-code comparison:** measure a common supported primal expression to
  isolate differences between AD paths. Disclose any expression introduced as
  a workaround for one path.
- **Best-supported-expression comparison:** measure each path using an
  appropriate ordinary expression of the same mathematical map. Check primal
  and derivative equivalence, including mutation and numerical tolerances.
  A workaround should not silently handicap the reference implementation.

For cross-package comparisons, verify the logical input map, conjugation and
objective normalization, not just dimensions. Keep any one-time fixture import
outside measured numerical work and disclose it. Equal truncation dimensions
or primal stopping tolerances do not imply equal approximation error: different
update/projector algorithms can produce different finite-resolution maps.
Validate each reverse gradient against its own original objective, then report
cross-package value/gradient discrepancies alongside resource use. Do not claim
an equal-accuracy ranking until that accuracy is established.

A detached converged warm start has zero parameter sensitivity at the start
of an unrolled derivative. Primal convergence therefore does not establish
convergence of that derivative: subsequent steps must propagate the missing
response. When comparing it with an implicit adjoint, test sensitivity to the
number of differentiated steps as well as finite differences with the declared
starting-state semantics. Label a finite-iteration response as such; do not
reduce its memory by silently freezing the environment or shortening the reverse
trajectory without checking gradient accuracy. These are structural acceptance
conditions, not evidence that one differentiation method uses less memory.

If an experiment excludes existing application AD, keep that isolation intact.
An allowed reference implementation belongs in a separate comparison environment,
not in the supposedly independent path.

Report first-call compilation separately from warmed execution. State whether
the timed region includes forward plus reverse, reverse only with prepared
state, gradient allocation/reset, workspace setup or communication. Report an
end-to-end fresh-gradient measurement when that is the intended use; a reused
buffer or reverse-only timing answers a different question. Keep valid primal
state and correct gradient baselines across repeated samples.

Distinguish runtime warmup from a numerical warm start. Inspect the original
entry's initialization defaults and executed solver path: supplying a converged
state does not establish that the solver reuses it. An entry may rebuild its
environment on every call. Match fresh-solve versus cached-state semantics
before comparing elapsed times, and include initialization and convergence when
claiming the cost from supplied inputs to a fresh gradient. Record solver work
or state reuse evidence; do not infer it from the benchmark wrapper alone.
Audit optional observables and diagnostics enabled by defaults as well: a scalar
energy entry may also compute unrelated quantities. Match these options through
the application's supported configuration, or disclose the additional work.

Use the same measurement protocol and comparable accuracy across alternatives.
Record warmup, sample/batch counts, GC/allocator policy and timing dispersion.
Run competing benchmarks sequentially; repeat or alternate matched runs when
drift matters. Identify shared-machine noise. Before generalizing a speedup,
measure relevant sizes and layouts: small-call overhead and large numerical
kernels can have different bottlenecks.

When the requested benchmark should expose distributed numerical speedup,
first qualify a workload with the original application entry: show a measured
primal speedup before timing its derivative at the same size, input and accuracy.
A tiny correctness fixture or a different hand-composed primal is insufficient
for that claim. Check that logical input values are identical across process
counts, then validate the full reverse gradient independently on that workload;
directional finite differences can check it without constructing it. Keep a
prepared synthetic state distinct from a physically optimized solution.

Qualification includes the response domain. If a physically relevant input
passes the application's stopping test but fails the implicit response's state
residual, retain that rejection as an applicability result; do not relax its
tolerance to obtain a timing. A passing input may support a separately labelled
benchmark, but does not establish support for the rejected one. After changing
the differentiated entry or from finite-iteration response to a fixed-point
response, remeasure: earlier implementations' timings are historical evidence,
not measurements of the new path.

For distributed timings, synchronize before each timed batch and report the
maximum rank elapsed time for completion, not only the root's local time or the
sum of rank times. Record actual CPU affinity, threads per rank, node count and
process counts. A multi-rank single-host result does not establish multi-node
scaling; compare resource use explicitly against a serial reference.

Concurrent MPI test jobs can each bind their ranks to the same cores even when
the test runner respects a total process budget. Audit affinity across jobs,
not just within one communicator. Before interpreting a timeout or slowdown as
a collective or derivative failure, rerun the case alone or with explicitly
disjoint resources; an unbound diagnostic run is another option. Keep placement
under caller/scheduler control, record the launcher flags, and do not turn a
machine-specific unbinding workaround into a library default. Concurrent
correctness-test timings are not a scaling benchmark.

Verify optimization settings for linked native dependencies as well as the
adapter. Separate a debugging build from a performance build and revalidate the
measured path. Record the selected factorization algorithm and numerical-library
backend: a default-configuration comparison can differ before AD is added.
Report primal and value-plus-derivative timings together; do not attribute the
whole cross-package timing gap to AD or compare a validated/warmed first timed
call with a true first invocation containing compilation as if they were equal.

## Locate the cost before choosing an optimization

Trace the executed path from the application through generic wrappers to
numerical kernels and their selected derivative rules. Profile CPU time and
allocation stacks. Inspect the actual generated derivative or augmented-forward
IR when the wrapper obscures saved state or native allocation calls.

Distinguish primal storage, cotangents, saved numerical operands, generated
control-flow tape, reverse temporaries, communication buffers and allocator/GC
work. A large tape may represent wrapper branches or iteration state rather
than a copy of the numerical input. An inactive input can still lead a selected
rule to construct an expensive shadow representation; inspect the rule and
call-site annotations before attributing that cost to numerical differentiation.

Keep managed-runtime bytes, native allocations, cumulative allocated bytes,
allocation counts and peak live memory separate. State the profiler's coverage
and sampling limits. Inclusive samples overlap with callees; do not add them as
independent costs. Static IR callsite counts are not dynamic call counts or time
fractions. Neither type-stable wrappers nor an allocation-free primal establish
an efficient reverse pass.

A process RSS high-water mark includes runtime/JIT state and allocator-retained
pages; it is not a measurement of live AD tape. For JIT-based applications,
record the first-call process peak separately, warm the exact measured path,
then measure the execution phase with its starting RSS and GC/allocator policy.
Do not compare a warmed process RSS ratio directly with another implementation's
malloc-only live-heap ratio. Neither cumulative allocation bytes nor a post-GC
snapshot supplies the missing peak.

Peak memory is the maximum of simultaneous live storage over time. Eliminating
a dependency in one response action does not bound the full objective's peak:
the final parameter pullback, observation contraction or another phase may
still require it. Measure the complete requested derivative after any local
change; do not add separately observed component peaks.

When attributing memory to a numerical backend versus an AD adapter, distinguish
the allocating routine from the owner that keeps its result alive. A backend
tensor constructor on the allocation stack does not make an AD-owned saved copy
or cotangent a backend workspace. Measure original primitives and their actual
production pullbacks separately, including live bytes while reverse is pending
and the reverse execution peak. At the complete objective's peak, classify
simultaneously live allocations using caller/lifetime evidence; keep saved
values, cotangents, derivative-rule intermediates, native layout/communication
buffers, factorization workspaces and unresolved allocations distinct. Primitive
ratios alone cannot establish the cause of the complete objective's ratio.
Validate a phase counter with known overlapping allocations and an independent
heap profiler; state initialization exclusions and interception coverage. Do not
add inclusive stack nodes or independently maximized phase/rank categories.

## Test a causal explanation

Use controlled variants to separate plausible causes, such as saved-input
copies, reverse temporaries, shadow/view construction, wrapper differentiation
and external-library substitution. Change one factor at a time where practical,
retain an adjacent baseline, and validate gradients before timing. Report
coupled changes explicitly: moving a rule boundary may bypass primal dispatch
as well as its differentiated tape, while bypassing a view may also remove
lookup and iteration. Do not assign all saved time to one component without
isolating it.

For factorization-heavy comparisons, measure the factorization alone and the
complete objective, then vary the factorization algorithm within one numerical
backend when supported. A serial driver using the same algorithm family and
library as a distributed driver helps distinguish algorithm cost from the
distributed execution path. A one-rank distributed run still includes that
path; its time is not a measurement of network communication. Match requested
factors and truncation semantics, check reconstruction and derivative agreement,
and distinguish a full factorization followed by truncation from a partial
solver. Similar algorithm names do not guarantee identical implementations.
Do not infer a communication-time percentage from differences of separately
timed medians, or promote a diagnostic serial replacement into a distributed
implementation without preserving ownership, memory scaling and AD rules.

Treat a reduced allocation count as evidence only about that count. It does not
establish fewer allocated bytes, a lower live peak, or faster execution; measure
each claimed outcome. If removing copies barely changes time, investigate the
remaining hot path. Keep application-storage shortcuts in the integration experiment; they
require a proven logical-to-physical map and are not generic SAIGA APIs.

For poor MPI efficiency, inspect derivative arithmetic after factor gathering,
not only collective calls. A distributed factorization can feed a replicated
serial pullback whose per-rank work does not shrink with process count. Measure
factor gathering, local factor algebra and forward recomputation separately;
label nested timers as inclusive and do not add their maxima into a purported
wall-time partition. Time spent in collectives can include waiting for unequal
local work, so it is not automatically network transfer time. A small dimension
relative to the distribution block/grid can also leave little useful work per
rank; establish this from actual shapes and ownership before attributing a
bottleneck to it.

Confirm which rule family the measured application actually executes. A tested
distributed retained-factor rule does not accelerate a different full-factor
rule merely because both are present in the same library. Trace registration
and dynamic call counts; record operand shapes and per-rank arithmetic work.
For a fixed logical input, work that stays constant per rank as process count
increases identifies a nonscaling component. Confirm matching logical operands
and outputs before calling that work replicated; equal counts alone are not
proof that ranks execute the same arithmetic.
For implicit response, record Krylov actions and residuals alongside these
counts so a change in iteration count is not mistaken for a kernel speedup.
Distinguish repeated primal recomputation inside an adjoint action from the
one-time converged solve; tape reuse is a separate memory/lifetime tradeoff,
not a consequence of replacing a local matrix kernel.

Use an isolated, gradient-validated numerical-kernel replacement to test a
suspected local arithmetic bottleneck while retaining the same communication,
iteration count, guards and threading. Faster replicated BLAS is still replicated
work: distinguish reducing that cost from implementing a distributed pullback.
Report elapsed time and speedup against each variant's own one-rank baseline;
an optimized serial baseline can reduce parallel efficiency even while every
multi-rank run becomes faster. Preserve the original benchmark and record the
instrumentation overhead before treating diagnostic timings as production data.

When replacing replicated products with distributed ones, use a validated,
optimized replicated BLAS path as the adjacent reference. Otherwise an apparent
MPI gain can mostly reflect replacing slow local loops. Measure the complete
value-plus-gradient path as well as the changed rule, including redistribution
and recomputation. Preserve validation costs too: a native BLAS call may omit
finite-input/output checks performed by its previous wrapper. Check owned
entries and coordinate failure across ranks, including empty owners; test the
failure path and measure with those checks enabled. Distinguish collective abort
from recoverable rejection rather than promising rollback after an abort.
A faster distributed rule can add one-rank overhead and leave
other replicated paths dominant. Report both same-rank improvement and scaling
from each implementation's one-rank run; do not infer a large-size or multi-node
limit from one small single-host case. For spectral rules, also follow the
[retained-factor and phase requirements](complex-primitive-ad.md#distribute-an-existing-spectral-pullback).

## Choose a small reusable boundary when measurements justify it

Implement a custom derivative formula with the application's existing numerical
library where that library supports the required operations. Reuse its tensor
contractions, adjoints, factorizations, redistribution and accumulation rather
than porting dense reference loops into a production adapter. A handwritten
mathematical pullback does not require a second numerical backend. In a
distributed application, gathering factors and repeating serial products on
every rank can erase the primal's scaling even when the gradient is correct.
Replacing those loops with local BLAS is a useful diagnostic intervention, not
a substitute for restoring the native distributed path. Keep elementwise
derivative coefficients on their existing owners; distinguish these necessary
local updates from reimplementing matrix multiplication. If a native operation
is missing, document the bounded fallback and its replication/memory cost.
Validate the actual selected reverse path, layouts, saved-state lifetime and
full gradient after reuse; a library call by name alone is not evidence of
distributed execution or improved performance.

Ordinary backend differentiation remains the default. First consider an
equivalent supported primal expression or a small representation/call-boundary
change. If wrapper differentiation dominates, consider a rule at the smallest
reusable operation that captures the relevant semantics, such as a matrix
product. A rule only at an external ABI call can leave expensive wrappers above
it; moving it higher is an option to measure, not a universal optimization.

Reuse an existing generic primitive's forward/reverse implementation when
compatible. Keep operation-level rules in the backend companion or binding,
and document input types, layout, activity, coefficients, aliases, mutation,
saved-state lifetime and derivative order. Do not replace an entire application
with a handwritten pullback merely to avoid wrapper costs. Check for conflicting
registrations and expose unsupported configurations explicitly.

Retain input snapshots unless the backend's overwrite/lifetime analysis or an
explicit contract establishes that reverse can still read the correct values.
Direct accumulation into a shadow needs correct transpose/conjugation, baseline
and alias semantics. An inactive input does not authorize removing an active
workspace shadow, marking a whole operation inactive, or sharing writable
cotangents with primal data. Handle constant-view overhead through a supported
representation or a justified rule; do not assume all view reverses are no-ops.

## Tune parallel granularity after restoring native storage

### Compare derivative scaling with the original operation

When the issue is poorer AD parallel efficiency, a faster configuration at one
process count does not answer it. Measure paired strong-scaling curves for the
original operation and its complete value-plus-gradient calculation, using each
path's own one-rank baseline. At fixed problem size define
`S(P)=T(1)/T(P)`, `E(P)=S(P)/P` and `H(P)=T_AD(P)/T_primal(P)`.
Then `E_AD(P)/E_primal(P)=H(1)/H(P)`: increasing AD overhead with rank count
quantifies the scaling gap independently of a same-rank speed improvement.

Qualify larger representative sizes with the original entry before drawing a
large-size conclusion. Increasing different dimensions can change contraction
aspect ratios, retained spectra and fixed-point work differently; record which
dimension changed. Check primal acceptance, response acceptance, full-gradient
consistency and iteration/action counts at every measured decomposition. Retain
rejected candidates; do not relax tolerances to populate a performance table.
If the original calculation still scales poorly, report that failure of workload
qualification rather than declaring the AD scaling problem resolved.

### Measure memory as a function of size and rank count

Pair the scaling study with per-rank peak memory, cumulative allocation and
allocation-count measurements for the original and differentiated paths. State
whether measurements cover the numerical call or whole-process startup, input
loading and output. Keep RSS distinct from requested live heap bytes; explain
allocator caching, direct-mapping coverage and instrumentation overhead. The sum
of individual rank peaks is an upper bound on simultaneous aggregate peak, not
a synchronized measurement. Exclude or separately identify diagnostic exports
that gather full fields after the timed calculation.

Audit an allocation's purpose, shape, ownership, lifetime and frequency before
calling it unnecessary or replicated. Distinguish distributed factor/tape payload,
replicated spectra and small solver coefficients, native-library workspaces,
adapter-induced full-field copies and per-element metadata allocation. Record
maximum and sum across ranks as well as how they change with problem size;
matching allocation sizes alone do not prove matching numerical contents.

For large-input qualification, vary input dimensions and auxiliary solver or
environment dimensions explicitly. Record the largest executed intermediate,
not just the number of differentiated input coordinates: native factorization
workspaces and saved factors can grow faster than the input vector. Compare
one accepted call with several calls on the same restored input. Distinguish
cumulative allocation growing with call count from growing live storage or
peak memory; account for bounded allocator/library caches before claiming a
leak. A few stable repetitions establish only that tested range. Check values,
full gradients, residuals and response work on the enlarged case as well as its
memory; success on a small correctness fixture does not certify large inputs.

Implicit response does not require retaining the complete convergence history,
but does not bound the reverse tape of one update to the primal's peak storage.
Measure the differentiated-to-primal peak ratio as well as rank scaling. If the
ratio is large, attribute the live peak to saved intermediates, factor/tensor
copies, solver bases and native workspaces before proposing a remedy. If an
experiment recomputes intermediates within an update, its acceptance must cover
replayed control flow, random samples, mutation and MPI collective order, as
well as the measured time/memory tradeoff. The existence of a replayable segment
does not establish a reduction in the complete calculation's peak. Do not infer
that implicit differentiation or distributed storage alone removes a capacity
limit, or call a large but released tape a memory leak.

For intra-update recomputation, prefer a replay boundary around an existing
native function whose owned input snapshots are smaller than its simultaneously
saved intermediates. Replay and differentiate the complete function, including
normalization and control flow, rather than reconstructing its formula in the
adapter. Ensure the replay body is differentiated without recursively selecting
the same checkpoint rule. A separately compiled replay must retain the effective
primitive derivative rules, spectral tangent/gauge conventions and input activity
of the unreplayed path; identical primal source alone does not establish the
same derivative. Check module-dependent rule selection explicitly.
An overwritten output needs both a fresh output shadow
and correct restoration of its previous shadow version after reverse; saving
inputs alone does not establish mutation correctness. Scalar pairings used to
invoke a distributed replay VJP still require one logical seed in the relevant
communicator. Check activity subsets, caller mutation, nonzero baselines and
reordered communicators, then validate the full requested gradient. Measure the
new complete peak: it may move to an unreplayed region, and combining two local
memory reductions need not yield the sum of their separate benefits.

A measured memory multiplier at one size is neither a constant-factor guarantee
nor a capacity upper bound. Hold the rank layout and measurement boundary fixed
while varying each relevant dimension, and report absolute primal and derivative
peaks alongside their ratio. Fixed overhead, allocation thresholds, changing
factorization workspaces and different simultaneous lifetimes can change that
ratio. Similar growth over a finite range does not establish an asymptotic bound;
do not extrapolate a safe problem size from one measured multiplier.

When attributing tensor-copy allocations, distinguish saved primal snapshots
from cotangent buffers initialized by copying and then zeroing. Omitting the
initial value copy does not remove the cotangent payload or shorten its lifetime.
Inspect which buffers coexist; an initialization change alone is not evidence
of a lower live peak.

Inspect activity at each response-operator boundary. A full VJP that produces
parameter cotangents only to discard them during a state-adjoint solve computes
results that action does not consume. Determine whether those results are
actually evaluated and which retained data also serve the required state VJP.
If testing a specialized action, keep the final parameter VJP needed for the
total gradient. Do not freeze the parameter's dependence in the overall objective.
Validate the operator's adjoint law, complete gradient and residuals, then measure
memory and time before claiming the specialization is useful.

When specializing saved operands, combine reverse demand with overwrite and
lifetime information. A constant operand can still supply values needed for
another operand's cotangent. Borrow an original value only if its storage,
aliases and contents remain valid until every reverse consumer finishes;
otherwise preserve a snapshot or a validated replay. Compiler overwrite/activity
metadata is binding-specific, not a portable guarantee from a similar rule in
another language.

An object address identifies neither a saved value's version nor its distributed
layout. Any reuse of owned snapshots must distinguish later mutation, address
reuse and layout/communicator changes, and keep each version immutable until
its last reverse consumer finishes. Audit the cache's own retention and lookup
cost; sharing storage is not by itself evidence of a lower end-to-end peak.
Test overlapping tapes and out-of-order reverse consumption, not only one
forward/reverse pair.
Before allowing rank-local cache hits to skip a copy or destruction, establish
that those native operations contain no collectives; otherwise differing hit
patterns can change the communicator's call sequence and deadlock.

Lazy cotangents defer evaluation; whether that avoids work depends on the caller.
Inspect the caller and closures: computing a full result and discarding components is
not demand-driven differentiation. Splitting response and parameter pullbacks
may retain two tapes simultaneously; consider their construction/release schedule
and measure the live peak. Pullback reuse changes the recomputation schedule and
saved-data lifetimes; neither its net speed nor peak-memory effect follows from
the word "reuse". Validate repeated seeds, shadow reset and tape ownership before
reusing a consuming reverse rule, then measure both effects.

Distinguish allocator checkpoints from AD recomputation checkpoints. Rewinding
an arena neither regenerates saved primal values nor restores mutation history;
buffers referenced by live pullbacks must not be recycled prematurely. Verify
the selected backend's actual mutation/buffer support instead of inferring it
from a primal allocator API. Likewise, a truncated factorization output does
not imply truncated saved factors: inspect closure captures and native reverse
workspaces. An alternative factor rule needs separate spectral-domain, residual
and full-gradient validation, plus peak measurement before calling it lower-memory.

When the goal is capacity beyond one node, report the worst rank and placement
of ranks on hosts, as well as aggregate storage. Summed RSS includes shared pages
more than once and is not an exact physical node peak. More ranks on one host
do not increase its installed memory; per-rank scaling there is evidence about
distribution, not proof of multi-node capacity. Validate an actual multi-node
run before claiming that limit has been removed. A cheap full-field gather may
still impose a memory-capacity floor at high rank counts, even when its current
wall-time contribution is small; prioritize memory and latency separately.

Compare process-grid choices using the worst-rank live peak as well as elapsed
time. A layout can reduce the capacity bottleneck mainly by redistributing
intermediates, with little reduction in aggregate storage. Balanced persistent
solver vectors do not certify balanced peaks from differently shaped contraction
outputs. Validate the complete gradient after a layout change and distinguish
an experimental grid-selection mechanism from a production default.

Look for copy-then-zero temporaries immediately overwritten by another result,
extra copies while transferring an owning closure into a tape, and index/view
helpers that allocate in an element loop. Prefer compatible reusable metadata
and moves where lifetime/aliasing contracts allow them. Validate metadata reuse
on nonidentity layouts and empty owners, and tape changes with repeated seeds,
saved-input mutation and nonzero cotangent baselines. Retain required saved
values; fewer allocations do not establish a speedup or permission to weaken AD
semantics. Test the memory measurement on known allocations and report unmeasured
paths instead of asserting that the whole derivative has no replicated storage.

### Select an intervention from the executed kernels

Removing whole-field replication does not remove a small-kernel scaling limit.
Inspect the shape distribution, block size and process grid of the expensive
executed kernels, including intermediate contractions and factorizations. Count
owned work at those boundaries: an empty partition in a persistent response
vector does not mean that rank is idle in every intermediate operation, or that
it may skip collectives. Distinguish avoidable replicated arithmetic from small
distributed kernels whose communication/startup costs dominate useful work.
Do not select a process grid by balancing only persistent state: that can worsen
the more expensive intermediate kernels. Validate the complete gradient after
changing the grid, including layouts with newly empty owners.

Compare MPI ranks and numerical-library threads under a fixed physical-core
budget when the backend supports both. Keep application OpenMP, BLAS threads,
MPI thread support and nested parallelism distinct. Give each rank a disjoint
CPU set large enough for its workers, verify the actual affinity and loaded
threading backend, and keep placement under caller control. Check that requested
thread counts take effect before timing; an ignored environment setting is not
evidence of a hybrid run. Run alternatives
sequentially with matched inputs, tolerances and response action counts; bracket
them with a repeated baseline when drift matters. Report time and core cost,
not just MPI-rank efficiency for a hybrid run. Hybrid execution is a measured
candidate, not a default improvement: small BLAS calls can become slower when
threaded. A different grid or block size must preserve native ownership and be
revalidated; it is not a reason to add per-action tensor repacking.

Prioritize candidates by their measured contribution to end-to-end time. A
frequent but cheap gather is not necessarily the dominant optimization target.
Use exclusive costs or controlled interventions for any speedup bound; inclusive
kernel and MPI timers overlap and cannot supply an additive Amdahl partition.
After each successful change, profile again because the limiting operation may
have shifted. Keep ineffective or inconclusive tuning results in integration
experiment records with their tested size and backend. Do not include those
attempts as effective techniques or empirical lessons in the shared skill.

## Validate and promote only the supported result

For a rule or representation change, exercise the supported partial activities,
nonzero gradient baselines, repeated calls, overwrite versus accumulation,
views/aliases and input mutation between augmented forward and reverse. For
complex rules, include transpose/conjugation and independent real/imaginary
coordinate checks under the documented cotangent convention. Verify rejection
before mutation for unsupported aliases. Use independent finite differences or
an adjoint reference, then return to the requested application composition.

Before promoting a prototype, run the relevant companion regression suite and
compatibility checks. Distinguish a diagnostic variant, a tested implementation
and a documented proposal. A small composition passing does not certify the
full operation family, higher derivatives, devices or distributed execution.

Report the observed bottleneck, intervention, remaining coupled effects,
correctness evidence and measured scope. Keep dated timings, package-specific
layouts and application reproducers outside the generic skill distribution.
Do not encode one experiment's speedup, preferred backend setting or compiler
workaround as a universal requirement. Skill guidance does not implement a new
AD algorithm or automatically enable an optimization.
