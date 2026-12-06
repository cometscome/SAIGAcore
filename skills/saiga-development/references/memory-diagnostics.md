# Diagnose memory by the question and the live peak

Use this procedure for excessive memory or a memory-efficiency claim. It is
conditional guidance, not a mandatory profiling suite for ordinary AD work.
Application-specific measurements and unsuccessful tuning belong in integration
records. A diagnostic method does not certify a particular optimization.

## Start with the complete requested calculation

Measure matched original and differentiated entries on the same input, accuracy,
activity and execution scope. A driver that also performs finite differences,
JVPs or full-field exports can measure their memory instead of the requested
gradient. Keep those validation tasks separate from the capacity measurement.
Record whether initialization, compilation, input loading and output are included.

Choose the metric for the question:

| Question | First measurement | Extend only when needed |
|---|---|---|
| Why is the peak large? | Complete-call peak and allocations alive at that instant | Trace owners and lifetimes of the dominant allocations |
| Will the process/job fit? | Uninstrumented RSS/device peak under the intended runtime and placement | Size/rank scaling and simultaneous node totals |
| Why is allocation expensive? | Time profile, allocated bytes and allocation frequency | Allocator/GC or copy-traffic attribution |
| Does storage leak across calls? | Live storage after matched restored-input calls | Ownership audit and a memory checker, separating bounded runtime caches |

Peak live requested bytes, process RSS, cumulative allocated bytes and allocation
counts answer different questions. RSS includes allocator-retained pages and
runtime/JIT state; cumulative allocation is not a live tape size. A post-call
or post-GC snapshot misses transient peaks. Do not compare ratios across metrics.

## Attribute the simultaneous peak before changing code

1. Locate the largest peak in the actual full derivative. Coarse phase labels
   narrow the search but do not finish the diagnosis. A phase peak includes
   storage retained from earlier phases, not just allocations made in that phase.
2. Capture the allocations still alive at that peak, their sizes/counts and
   allocation paths. The final allocation that raises the peak is not necessarily
   its main owner. Do not use cumulative allocation hot spots as a substitute.
3. Trace the large allocations to their logical owner and release point:
   saved primal values, cotangents, generated control-flow tape, solver state,
   current numerical outputs, temporary workspaces, layout/communication buffers,
   and unresolved storage. A native constructor may allocate an AD-owned copy.
   A copied-then-zeroed tensor may be a cotangent, not a saved primal value.
4. Explain which lifetimes overlap. Include earlier consumers' saved values,
   eagerly allocated zero shadows, nested tapes and pending reverse work. Tie
   the largest owners to the source/rule or generated derivative that retains
   them. Inspect IR only when source and allocation paths leave that unresolved.
5. Reconcile disjoint live-allocation categories with the measured total. Retain
   a small/unresolved bucket and coverage limits. Do not add inclusive stack
   nodes, independently maximized phases, or shared backing storage twice.

Stop attribution when the dominant owners and lifetime overlap explain the
excess well enough to test a specific intervention. Do not require every byte
to have a source line. Stripped/generated code may permit function-level
attribution only; validate symbolization, including executable load offsets.

For new instrumentation, test known overlapping allocations and releases; check
that its peak agrees with its own category sum and a matched numerical result.
Report excluded allocations, sampling, thread coverage and profiler overhead.
An independent profiler is useful when accounting is inconsistent or coverage
is uncertain; it is not required on every run or every primitive. Instrumented
RSS/time includes diagnostic costs and must not become the capacity/speed result.

## Add only the diagnostic that resolves the remaining uncertainty

- Measure individual primitives and their production pullbacks when attribution
  leaves backend work versus AD ownership ambiguous, or a primitive is itself
  the requested target. A primitive memory ratio alone cannot explain the full
  objective; a full primitive sweep is not a prerequisite for peak attribution.
- Use repeated calls and a memory checker for suspected leaks, invalid access,
  or changes to ownership/destruction. A large released tape is not a leak, and
  stable RSS does not prove leak freedom. Do not rerun a leak campaign solely
  because a correct computation has a large one-call peak.
- Vary dimensions and rank layouts for a scaling or capacity question after
  locating the peak. Include intermediate shapes, not only input size. Neither
  one multiplier nor a finite sweep is an asymptotic capacity guarantee.
- Collect allocation counts/traffic for an allocation-overhead hypothesis.
  Fewer allocations or removal of copy-then-zero initialization does not remove
  the cotangent payload or shorten its lifetime.
- Reprofile after a material change or an unexplained peak shift. Once matched
  validation and the requested measurement pass, avoid repeating unrelated
  checks without new evidence.

## Test an intervention against the identified owner

Change the owning rule, storage lifetime or replay boundary that actually
contributes to the peak. Preserve the original numerical map and active inputs;
do not freeze a physical response or shorten an unroll to lower memory silently.
Input snapshots cannot be removed merely because an operand is inactive: its
value may still be required for another operand's cotangent. Borrowing requires
valid storage, contents and aliases through the last reverse consumer.

A recomputation experiment must preserve the native function, control flow,
random samples, mutation versions and collective order. Prevent recursive
selection of its own checkpoint rule. Replay inputs may need owned snapshots;
an allocator arena reset is not numerical replay. Snapshot sharing must distinguish
value versions and layouts, and must not make rank-dependent cache hits skip
collectives. These are correctness conditions, not demonstrated savings.

Validate the changed semantics (for example saved-input mutation, nonzero
cotangent baselines, partial activity and complex seeds), then the full gradient
against the original objective. Measure the complete before/after peak and
uninstrumented time/RSS under matched conditions. Local savings can leave the
global peak unchanged or move it elsewhere. Keep a negative result in the
experiment record, not in the skill as an effective technique.

## Expose validated speed/memory priorities without changing the derivative

When offering resource policies, let them select saved-value retention and
recomputation, while preserving the original objective, active inputs, response
scope and accuracy requirements. Freezing a dependency or relaxing convergence
is a different calculation, not a memory policy. Describe each mode as a
priority: neither a universally fastest path nor a fixed memory multiplier
follows from its name. This is a configuration/acceptance contract; the measured
benefit remains scoped to the integration's tested workloads.

Make policy resolution explicit. Define precedence between named presets and
individual switches; resolve or reject stale/conflicting cached settings rather
than silently running a hybrid. State whether selection requires rebuilding or
is supported at runtime. Record effective switches and identify the executable
and linked/selected derivative path: a requested mode label does not establish
which code ran. When changing resolution logic, test policy transitions in a
reused configuration as well as fresh configurations and invalid selections.

Validate each policy against the original objective, then compare complete
gradients and relevant primal/response residuals across policies. Agreement
between modes alone is insufficient because they can share a derivative error.
Measure paired end-to-end time and peak memory under matched inputs, numerical
work, ranks, threads and placement; keep profiler runs separate from speed and
capacity runs. Report absolute values and matched primal baselines for each
metric. Do not combine an earlier live-heap ratio with a later RSS ratio, or
different sizes/revisions, to claim one reduction. Use these results to explain
the tradeoff rather than promising a universal bound.

For MPI, keep policy choices compatible across each participating communicator.
A rank-local replay decision must not change collective participation/order;
recomputation is distributed execution, not merely a local storage choice.
Preserve native distributed storage rather than gathering replay inputs.

## MPI accounting when relevant

For capacity, report the worst rank and actual host placement. Sum simultaneous
rank usage for a job/node total; a sum of separate rank maxima is an upper bound,
not a measured simultaneous peak. Summed RSS can double-count shared pages.
Single-host rank scaling does not demonstrate multi-node capacity.

Inspect ownership and contents before calling equal-size arrays replicated.
Distributed inputs can produce imbalanced intermediate peaks or replicated
workspaces. Small spectra/solver coefficients differ from full-field copies.
Retain native storage and the communication schedule when changing lifetimes;
do not introduce a gather or repacking merely to simplify measurement/replay.
