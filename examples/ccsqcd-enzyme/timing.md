# CCS Clover MPI timing, 2026-12-03

The measured action-plus-gradient path gets faster with MPI on this host.
At fixed global volume 8x8x4x8 (2,048 sites), four ranks reduce the median from
106.23 ms to 32.09 ms: **3.31x speedup, 82.8% parallel efficiency**. The smaller
4x4x2x4 (128-site) case reaches 2.67x. These are warm single-host measurements
of this binding, including its Python driver, solves, residual acceptance and
operational MPI. They are not multi-node or production-size performance claims.

## Measured times

Each entry is milliseconds per call: the median of 18 batched samples from
two fresh MPI launches, nine rounds each. Each sample is the maximum elapsed
batch time over ranks divided by that batch's repeat count. The 1-rank baseline
is the MPI build with a 1x1x1 process grid, not a different serial application.

### Fixed global lattice 8x8x4x8

| Ranks / spatial grid | Two solves, action and residual checks | Reverse from saved solutions | Action + gradient | Total observed range | Total speedup | Efficiency |
|---|---:|---:|---:|---:|---:|---:|
| 1 / 1x1x1 | 67.24 | 39.04 | 106.23 | 105.13–111.38 | 1.00x | 100% |
| 2 / 2x1x1 | 35.71 | 20.65 | 56.81 | 55.86–69.75 | 1.87x | 93.5% |
| 2 / 1x2x1 | 35.74 | 20.56 | 56.39 | 55.82–69.55 | 1.88x | 94.2% |
| 4 / 2x2x1 | 19.99 | 12.00 | 32.09 | 31.74–32.58 | 3.31x | 82.8% |

The separate launches gave total medians 105.64/106.71 ms for one rank and
31.96/32.16 ms for four ranks. The two split directions have similar medians;
their small difference is not evidence that one direction is intrinsically
faster. There were occasional slower two-rank samples; the full ranges above
retain them rather than filtering them out.

### Fixed global lattice 4x4x2x4

| Ranks / spatial grid | Two solves, action and residual checks | Reverse from saved solutions | Action + gradient | Total observed range | Total speedup | Efficiency |
|---|---:|---:|---:|---:|---:|---:|
| 1 / 1x1x1 | 4.764 | 2.495 | 7.337 | 7.291–7.406 | 1.00x | 100% |
| 2 / 2x1x1 | 2.898 | 1.392 | 4.349 | 4.325–4.697 | 1.69x | 84.3% |
| 2 / 1x2x1 | 2.886 | 1.380 | 4.328 | 4.289–4.359 | 1.70x | 84.8% |
| 4 / 2x2x1 | 1.916 | 0.781 | 2.747 | 2.738–2.766 | 2.67x | 66.8% |

The full operation is measured directly. Independently measured stage medians
need not sum exactly to its median. Speedup is T(1)/T(P); efficiency is speedup/P.

## Breakdown and interpretation

At 2,048 sites, a single native `D x=b` solve, including its packing and clover
preconditioner setup, takes 23.47 ms with one rank and 6.91 ms with four ranks
(3.40x). The separately timed reverse takes 39.04 -> 12.00 ms (3.25x).
Both contribute to the observed full-path improvement. Reverse excludes fresh
solves but includes the actual halo reverse, static-activity agreement checks,
fresh numerical gradients and replicated-kappa gradient reduction.

At 128 sites, gauge-halo exchange alone takes 43.4 microseconds with one rank
and 62.0 microseconds with four ranks; spinor exchange takes 9.2 -> 12.6
microseconds. These tiny exchanges become slower even though the whole
calculation becomes faster. At 2,048 sites the gauge exchange is 223.2 -> 140.9
microseconds. These standalone halo tests include packing and memory copies,
including local periodic routes; they are not network-only latency or bandwidth
measurements. They cannot be summed to infer the full solver's communication
time, because its spinor traffic uses the original solver routines.

The lower efficiency on the smaller lattice is consistent with communication
and driver overhead becoming a larger fraction of the work. This is an
interpretation, not a per-instruction attribution. Clover's many temporary
allocations documented in the main README remain; this timing experiment does
not optimize them or demonstrate allocation-free execution. No analytic-force
implementation is timed, so these numbers do not measure AD versus analytic
force overhead. Removing solves from the AD tape does not remove their elapsed
time from the full action-plus-gradient measurement.

## Conditions and correctness

- Host: AMD EPYC 9554, 64 reported cores, one hardware thread per core, Open MPI
  5.0.8. Actual rank affinities were cores 0, 1, 2, 3 as applicable; one core per
  rank, no oversubscription. OMP, OpenBLAS and MKL thread counts were set to one.
- Flang/LLVM 21.1.8, Enzyme commit
  `6d31bfedec0202322bb29e7f3130817680bac66c`. Numerical source is built with O2;
  the O1 AD input is differentiated and optimized with O2/LTO. All grids use the
  same flags. The largest fixed-shape optimization took minutes and is outside
  these execution measurements. Each job uses a 256 MiB stack limit.
- Fixed phi, SU(3) input generated with seed 248, kappa=0.08, csw=1, periodic
  boundaries. Solver tolerance 1e-13 and the existing true-residual acceptance
  threshold 5e-11. The two factor iteration counts are 20/20 for 128 sites and
  23/22 for 2,048 sites, identical across all decompositions and launches.
- Input hashes, action values, kappa gradients and **every gauge-gradient
  component** are compared before accepting speedups. Maximum normalized
  decomposition difference: 1.05e-15 at 128 sites and 3.54e-15 at 2,048 sites.
  Independent-stencil error is at most 1.84e-15; true relative residuals at most
  7.91e-14. Fresh-solve finite differences at h=1e-5 pass the stated 2e-6 bound:
  maximum gauge error 9.61e-7, kappa error 3.19e-8. Normalization of these errors
  is `abs(FD-AD)/(1+abs(FD))`; small steps on an extensive action lose precision.
- Exactly 12 complete diagnostic WRITE statements in native `bicgstab_hmc.h90`
  are omitted in every timing build. All remaining solver text is identical
  to the archive. Arithmetic, stopping logic and residual checks are unchanged.
  The quiet 128-site outputs also match the earlier original-logging builds.
  Ordinary validation builds retain the original diagnostics.
- Three warm calls per operation precede pilot selection of a batch length,
  targeting 50 ms, clamped to 2–256 calls. Cases are interleaved in a fixed
  randomized order over nine rounds. A barrier precedes each batch; the MAX
  reduction is outside its elapsed time. Fresh-launch order is reversed on
  the second pass. Raw values, launch medians, ranges and quartiles are retained.
- Compilation, MPI startup, plan preparation, input generation, reference
  validation and global gathers are excluded. The timed computation uses local
  fields. Python loop/driver overhead and the operation's MPI are included.
  Global oracle arrays exist only for validation outside the timers.
- This is a shared host, not an exclusive reservation. Our builds finished
  before timing and our benchmark jobs ran sequentially; other host jobs were
  not stopped. The one-minute load average ranged from 8.89 to 10.00. CPU boost
  and the default allocator policy were retained. User/system times, page
  faults and context switches are recorded per rank; no major faults occurred
  during the measured sections. These limits matter when extrapolating results.

## Reproduction and artifacts

From the repository root:

```bash
bash examples/ccsqcd-enzyme/benchmark_mpi.sh
# Once the dedicated timing builds already exist:
CCS_TIMING_SKIP_BUILD=1 bash examples/ccsqcd-enzyme/benchmark_mpi.sh
```

The script runs 1x1x1, 2x1x1, 1x2x1 and 2x2x1 grids for both shapes. Large fixed
arrays can make compilation slow. `CCS_TIMING_RESULTS` selects the output
directory; the default is ignored `build/timings/`. Each run has a timeout and
aborts collectively on a failed validation. `summarize_timings.py` rejects
inconsistent inputs, solver iterations or numerical results before calculating
speedups. Raw gradient NPZ files and process-binding logs stay in the build tree.

Recorded evidence is in [results/timing-20261203](results/timing-20261203/):
[summary JSON](results/timing-20261203/summary.json),
[all stage timings as CSV](results/timing-20261203/timings.csv),
[provenance and quiet-build comparison](results/timing-20261203/provenance.json),
per-launch samples, source changes and CPU/MPI information. This is evidence for
the tested 1–4-core range on one host, not a prediction of multi-node scaling.
