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

For a memory investigation, use [memory diagnosis](memory-diagnostics.md).
Start with the complete requested calculation and identify its peak's live
owners before selecting a local optimization. That procedure distinguishes
capacity, allocation traffic and leaks, and makes additional measurements
conditional on the unresolved question. Do not run every memory check as a
fixed integration checklist.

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

### Measure memory when capacity or distribution is the question

Use the [memory diagnosis procedure](memory-diagnostics.md) for paired primal
and derivative peaks, simultaneous ownership, and per-rank accounting. Extend
the study over dimensions or rank counts when testing a capacity/scaling claim;
a broad sweep is not a prerequisite for locating one excessive peak.

An implicit solve avoids retaining a whole convergence history, but its local
VJP or a later observable can still dominate memory. A matrix-free action and
native distributed storage do not by themselves bound the peak. After a
measured improvement, check whether a different phase has become dominant.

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
