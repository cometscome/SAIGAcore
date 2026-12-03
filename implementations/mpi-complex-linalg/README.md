# MPI complex linear algebra AD

Optional first-order complex128 CPU companion for C++, Julia and Fortran.
The numerical matrices and factors are block-cyclic distributed. ScaLAPACK
executes products, QR, SVD and physical conjugate transposes on the supplied
communicator. Explicit JVP/VJP laws use distributed products and solves; Enzyme
differentiates the ordinary surrounding program. No application AD code is used.
This is an opt-in companion, not automatic registration for arbitrary library
objects, MPI calls, BLAS names or the existing Julia SAIGACore halo runtime.

For another decomposition, consult the
[MPI portability procedure](../../skills/saiga-development/references/mpi-portability.md).
It explains what must be adapted and validated; it does not extend this
implementation to every listed communication pattern.

## Supported map

| Kind | Primal | AD scope |
| --- | --- | --- |
| 1 | `U = A B` | product JVP/VJP, independent input activity in reverse |
| 2 | thin `Q = qr(A).Q`, `m >= n` | Q-only, full column rank, real diagonal R gauge |
| 3 | thin `A = U diag(s) Vh` | tall/wide, positive separated simple spectrum; invariant losses |
| 4 | `U = Aᴴ` | physical redistribution and conjugation in forward and reverse |
| sum | scalar `MPI_Allreduce(SUM)` | sum every rank's use in reverse, consume output seeds |

Use `g = ∂L/∂Re(z) + i ∂L/∂Im(z)` and `dL = Re(sum(conj(g) dz))`.
The final objective is real. SVD JVP includes imaginary diagonal phase response
and rectangular complements. VJP rejects cotangents depending on arbitrary
singular-vector phases. The declared gauge is `Im diag(Vᴴ dV) = 0`; arbitrary
raw singular-vector outputs are not a portable differentiable API.

Derivative-domain guards: relative QR diagonal magnitude above `1e-10`, SVD
`smin/smax > 1e-10`, normalized squared singular-value gaps above `1e-9`, factor
orthogonality within `1e-8`. The primal factorization alone can support inputs
outside this derivative domain. Rejection does not prove every invariant
observable is nondifferentiable. No clustered/zero-spectrum, higher-order,
full-QR R-output, GPU or distributed fixed-point rule is supplied here.

## Distribution, ownership and memory

- Setup duplicates an application MPI communicator, preserving its rank order.
  BLACS uses a row-major `nprow × npcol` grid. Source coordinates are `(0,0)`;
  blocks are square with caller-selected positive size.
- Local buffers are compact column-major complex-double pairs without padding;
  descriptors and logical index maps come from the prepared plan. All ranks must
  own at least one local row and column of every used layout, including small
  factor cores. Empty local matrices are explicitly rejected.
- MPI, BLACS, ScaLAPACK and BLAS/LAPACK must use compatible libraries and LP64
  integers. The default tested provider is OpenMPI 5.0.8 plus ScaLAPACK 2.2.1
  and LP64 OpenBLAS. An unrelated ILP64 `liblapack` must not preempt these symbols.
- Full rectangular inputs/factors are not gathered to a root. QR/SVD derivative
  algebra **does replicate square cores of size `r × r`** via Allreduce, plus
  singular values (`r = min(m,n)`). For square inputs this core is input-sized.
  The implementation does not promise bounded per-rank memory or strong scaling
  when `r` grows. It allocates native scratch, owned tapes and reverse temporaries.
- SVD singular values are replicated. Their reverse seeds are summed across
  ranks before use. Input matrices and gradients are partitioned; existing local
  gradient baselines are added exactly once, with no all-reduction of baselines.
- Allreduce's pullback sums all rank-local cotangents. The driver seeds a single
  logical final output (tests use rank `np-1`, seed `-1.3`), rather than changing
  the collective's pullback to avoid replication. Intermediate rank-dependent
  uses are tested separately.

## API and lifecycle

`include/saiga_mpi.h` declares the C ABI. Prepare a grid, then operation plans;
query local lengths and indices before allocating buffers. Plan handles, shape,
activity and collective call order must be compatible on all participating ranks.
C++/Fortran register `src/rules.c` in the LLVM module exactly once. Julia loads
`julia/SAIGAMPIComplexLinalg.jl` and uses its explicit EnzymeRules registration.
The Fortran module is `fortran/saiga_mpi_complex_linalg.f90`.

The uniform operation takes `(handle, A, B, U, s, Vh)`; arguments irrelevant to
its kind are ignored. `apply_checked` and `jvp_checked` return status; augmented
forward returns an owned tape handle, zero on failure. Query `saiga_mpi_error()`
for the diagnostic. Reverse adds requested input cotangents and zeros used output
seeds. All five shadow addresses must stay unchanged between augmented forward
and reverse, including placeholders. Caller arrays must stay allocated through
reverse, though numerical input values may change because the tape owns copies.

Close plans only after their tapes are consumed, then close grids before MPI
finalization. Closing with live dependents is rejected; normal close is
idempotent. `saiga_mpi_init/finalize` initialize/finalize MPI only if this companion
owns initialization; an application that already initialized MPI retains that
responsibility. Calls are synchronous on the MPI main thread (FUNNELED), not a
thread-safe registry. There is no tape cancellation API: after a rejected reverse,
correct the seeds/storage and retry before closing its plan.

Alias/domain/compatible-metadata checks are collective where a valid plan is
available, before output or gradient commits. Julia shape/activity/alias
preflight uses a collective validator so one rank's bad shape cannot strand
other ranks in native arithmetic. Correct buffer sizes, alignment, allocation
lifetime, valid handles and compatible schedules remain caller obligations.
Bad Julia dispatch, stale handles on only one rank, allocation/transport failure
or different collective order are not recoverable distributed errors. Raw LLVM
rule entrypoints are fail-fast, not a recoverable exception interface.

The raw LLVM custom ABI can use equal primal/shadow addresses to represent a
static Const pointer in reverse. A caller must reject an aliased *active* shadow
before that representation is formed. Julia checks explicit annotations before
crossing the C ABI. Tests cover both reverse partial-input choices and input
preservation. Forward LLVM tests use duplicated numerical inputs; the pinned
backend cannot adapt this custom forward rule to an arbitrary Const pointer.
Do not claim unrestricted forward partial activity from the reverse tests.

A separate product boundary, `saiga_mpi_fixed_rhs`, supports an explicitly frozen
RHS such as a random sketch. `saiga_mpi_set_fixed_rhs` snapshots it outside AD;
updates are forbidden while the plan has tapes. This models a fixed sample and
has no sample derivative. Use the ordinary product boundary when RHS derivatives
are wanted. It is not a way to hide active operator parameters.

Flang 21 loses integer type information for 64-bit handles loaded from mixed
metadata. The Fortran wrappers annotate **only the 8-byte integer handle** using
`__enzyme_integer`, which Enzyme removes after processing. No mixed object or
numerical data is declared inactive. `results/fortran-ad-initial-failure.txt`
retains the original failure. Marker-containing bitcode requires the Enzyme pass;
standalone non-AD callers can use the raw `bind(C)` interfaces. Scratch buffers
are written by the primitives before use; avoiding unnecessary whole-array
initialization also avoids ambiguous Flang memset type inference.

## Reproduce

From the repository root, with the common serial companion and toolchain
dependencies installed, select compatible libraries in your own environment:

```bash
export SAIGA_FORTRAN_TOOLS=/tmp/saiga-fortran-tools
export SCALAPACK_LIBRARY=/path/to/lp64/libscalapack.so
export SAIGA_BLAS_LIBRARY=/lib64/libopenblas.so
# Select a Julia environment/depot with compatible Enzyme, without changing globals.
export JULIA=julia
bash implementations/mpi-complex-linalg/test.sh
```

`SCALAPACK_LIBRARY` is required; no application-specific build directory is
assumed. `MPIEXEC`, `JULIA`, `SAIGA_JULIA_PROJECT`, `JULIA_DEPOT_PATH`, and the
other library paths can be configured. `SCALAPACK_SOURCE` optionally records a
source checkout's revision in the provenance file.
The Julia fixture uses OpenMPI's `OMPI_COMM_WORLD_SIZE` for initial grid setup
and the native companion's MPI initialization; it does not mix MPI.jl and a
second MPI provider. LLVM 21.1.8 / Enzyme commit
`6d31bfedec0202322bb29e7f3130817680bac66c` and Julia 1.12.6 / Enzyme 0.13.221 are
the tested versions. Generated IR compilation retains the scoped LLVM 21
`-enable-gvn-memdep=false` workaround; upgrading the compiler requires rerunning
tests, not assuming that option is universally necessary.

The suite actually runs Enzyme forward and reverse, not coordinate JVPs standing
in for reverse. `run_tests.sh` executes built tests; `compare.py` checks completion
markers and cross-language/decomposition results. Evidence is in `results/`.
The comparison requires all 16 declared AD runs and the three contract runs;
missing language/rank cases cannot count as success. `test_compare.py` exercises
missing logs, wrong rank metadata, missing completion markers and nonfinite
primal errors. Rechecking saved logs is distinct from running the suite afresh.

- Each C++/Fortran/Julia primitive composition: 368 real/imaginary coordinate
  finite differences, product, Q-only QR, tall/wide SVD and adjoint. Independent
  serial LAPACK references (Julia also uses its own LinearAlgebra), duality,
  nonunit logical seed, rank-dependent intermediate reductions, repeated gradient
  accumulation, both reverse partial activities, input preservation, zero tangent.
- Actual 1/2/4 MPI processes, 2×2 and 1×4 process grids, reordered communicators
  for C++/Fortran/RSVD. Julia tests use ordinary communicators.
- Separate block-size-2 tests independently verify labelled local ownership and
  physical conjugate transpose, rank-local metadata/alias errors, saved operands
  across mutation, output-seed consumption, rank/gap rejection without output
  commit, live-plan/tape close refusal, phase-dependent SVD seed rejection followed by
  successful retry, and intermediate reduction adjoints.
- C++ matrix-free RSVD: `A(X)=L(RX)`, `Aᴴ(X)=Rᴴ(LᴴX)`, fixed stored complex
  Gaussian sketch (seed 82314), QR, compressed SVD, rank-2 phase-invariant
  reconstruction with `sqrt(s)` scaling. No assembled A in the differentiated
  path. An independent serial oracle *does* assemble A. Both operator captures
  L/R are differentiated, including the sampled basis; 192 coordinates are
  checked. This is a synthetic composition, not a package-specific adapter,
  converged environment derivative or complete physical objective.

Small test arrays have fixture capacities; native library buffers are dynamically
sized. These correctness tests do not establish production performance.
