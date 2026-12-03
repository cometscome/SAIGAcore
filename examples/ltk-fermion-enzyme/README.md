# LTK Wilson–clover AD, active Csw and paired HMC

This bounded serial CPU experiment differentiates the actual LTK Wilson–clover
operator with Enzyme, while keeping CG outside the differentiated call graph.
It supplies separate `ltk_hmc_ad` and `ltk_hmc_original` executables. Both use a
new deterministic driver, the original LTK solver and gauge update, and either
AD or original analytic forces. This is not a replacement of every upstream
main program or support for all LTK actions.

Read [the physical source audit](physics-audit.md) and
[the inverse quadratic contract](../../spec/profiles/inverse-quadratic-solve-v0.md).
The saved bilinear is a derivative functional; HMC uses the true inverse action.

## Reproduce

Required: Linux x86_64, Python 3, Bash, Flang/LLVM 21.1.8, and Enzyme commit
`6d31bfedec0202322bb29e7f3130817680bac66c`. The exact tested conda packages
are in `toolchain-linux-64.lock`. With micromamba, git, CMake and a C++ compiler
installed, `setup_toolchain.sh` installs the pinned environment and builds
Enzyme. It needs network access and several GB of disk/RAM. The fresh dependency
installer is supplied as a recipe; archive recompilation is tested using the
existing pinned toolchain. It is not a claim of testing every host or OS.

```bash
export SAIGA_FORTRAN_TOOLS=/absolute/path/to/fortran-tools
bash setup_toolchain.sh
export LTK_SOURCE=/absolute/path/to/Lattice-Tool-Kit
# LTK commit d1cb032f7851f73f0e9a750ed5c6d258f5d621f0;
# source files are checked by SHA256, so an archive needs no .git directory.
bash build.sh
bash build_hmc.sh
ulimit -s 65536
./build-hmc/ltk_hmc_original
./build-hmc/ltk_hmc_ad
```

Run from this example directory (or use absolute script paths).
`LTK_FERMION_BUILD` selects a build directory; `LTK_SHAPE=4,4,4,4` changes the
compile-time lattice. `build.sh` defaults to exhaustive 2^4 finite differences
and a tiny dense oracle; do not use its dense test for large lattices.
`build_hmc.sh` builds both executables and runs force, MD and chain checks.
`LTK_HMC_PRECISION=original` preserves original SU(3) kind choices; the default
`fp64` fixes CMPLX, the implicit determinant kind and pi identically in both
paths. Use different build directories for these cases. A 64 MiB stack is set
by the HMC build script; set it again before invoking the executables directly.
Native O2 builds disable loop unrolling to bound compile cost on larger fields.
No LAPACK, Julia, MPI or GPU is required by this driver.

Scope is beta=1.9, hopping=0.08, r=1, Csw configurable, zero chemical potential, isotropy=1,
periodic gauge/spatial fermion and antiperiodic temporal fermion boundaries.
HMC defaults to Csw=1; set `LTK_CSW=1.7` for another coefficient.
Other unsupported bridge parameters are rejected. Four HMC trajectories use fixed
RNG initialization, length 0.2 and eight leapfrog steps; source and momenta
refresh each trajectory. To change production physics, extend contracts/tests
and the driver deliberately; there is no arbitrary input-deck support here.

## Evidence and adaptations

`prepare.py` stages pinned original source and extracts the Wilson and clover arithmetic.
It lifts COMMON gauge state to an argument, localizes module scratch, and
replaces allocatable field results by fixed-size results. This preserves the
numerical formulas but is a source representation change. Raw diagnostics in
`results/` record the active-global/allocatable-runtime obstacles. The separate
LLVM metadata bridge modifies scalar type annotations only, with rejection
checks for unaudited casts and calls. No hand-written Dirac derivative is used.

Validation includes an independent Wilson–clover stencil and adjoint law, native CG
versus independent dense action, all 1152 real link coordinates, full-action
finite differences with fresh solves, dense direction/step sweeps, two SU(3)
boundary generators, seeds, accumulation, ghosts and solve rejection. True
relative residuals of both factor equations and the normal equation must be
below 1e-12; the original squared absolute stopping threshold is 1e-26.

HMC checks include each force, paired states, reversal, H=K+S energy-error
scaling, and paired four-trajectory chains. Raw precision and shared FP64 are
reported separately. Warming plus seven trials gives force and eight-step MD
median/min/max wall times. Force times include solves and equal residual
checks. MD times exclude refresh, energy/acceptance, setup and compilation.
This is a short functional check, not an equilibrated ensemble study.

See `results/` for logs and `report.md` / `report.pdf` in the distribution for
measurements and limitations. MPI, preconditioning, active phi,
smearing, higher derivatives, scalable memory use and production stability are
not certified by these results.

## Distribution

`package.sh OUTPUT_DIRECTORY` creates a source ZIP containing the full pinned
LTK archive, this adapter, contracts, logs and build wrappers. It retains the
upstream GPLv3 license and attribution, and excludes binaries and toolchains.
The companion report is supplied alongside the ZIP. Build inputs and archive
content have SHA256 manifests. LTK source is included only in the generated
archive; it is not vendored into the SAIGA source tree.


### Allocator-controlled timing

Default glibc heap trimming materially affects the analytic-force standalone
chain. For matched heap retention, set both `MALLOC_TRIM_THRESHOLD_=-1` and
`MALLOC_MMAP_THRESHOLD_=16777216` for **both** executables. Retain default-policy
results separately. `compare_chains.py BUILD_DIR OUTPUT.json` runs one warmup
per process mode and seven alternating-order full-process measurements;
`ltk_hmc_benchmark original|ad` measures repeated chains in one process. The clover
report's main timing table uses matched heap retention. Older default-policy
Wilson measurements are retained as historical diagnostics, not clover timings. These settings change memory
management policy and can retain more heap; no peak-memory claim is made.

## Active clover coefficient (2026-12-03)

The differentiated operator is D(U,c)=D_W(U)+c C(U). `reverse_bilinear`
returns U gradients at fixed c; `reverse_csw` makes only c active;
`reverse_joint` makes both active. They differentiate the same scalar
-2 Re(eta^dagger D chi) with fixed saved solve vectors. `prepare_solve` must
succeed first, and U, phi, c and operator settings must remain consistent
through reverse. These low-level wrappers do not track versions of every input.
The scalar result is the partial derivative of the inverse action at fixed U
and phi. It does not differentiate source generation, a tuning formula for c,
the HMC trajectory or an ensemble expectation.

The clover matrix is rebuilt from U and c inside AD, including at c=0.
LTK's original operator cutoff abs(c)>0.001 and force cutoff abs(c)>1e-5 are
removed in staged sources to define a smooth family. Near zero this deliberately
changes the legacy branch semantics; it is not the derivative of that dead zone.
At c=1 and 1.7 both original branches are active and the arithmetic agrees.
The cimaglink in/out alias becomes one in-place argument; a trivial ivec2
constructor becomes integer field assignments. Explicit active caller-owned
scratch avoids pathological LLVM aggregate-zero expansion at 4^4.

`test_clover.f90` checks c=0, 1e-6, -0.5, 0.5, 1 and 1.7 on 2^4 and 4^4:
independent primal/adjoint, coefficient insertion, separate/joint activity,
fresh-solve U/c finite differences, combined directions, seeds, accumulation
and unchanged inputs. The 2^4 test also checks a dense inverse;
`test_fermion.f90` checks all 1152 real gauge coordinates at c=1.
Clover logs live in `results/clover/`; older `results/` logs are Csw=0 evidence.
The clover HMC report uses 4^4, c=1, matched FP64 and allocator settings.

```bash
LTK_SHAPE=4,4,4,4 LTK_CSW=1 LTK_FERMION_BUILD="$PWD/build-clover-4444" \
  MALLOC_TRIM_THRESHOLD_=-1 MALLOC_MMAP_THRESHOLD_=16777216 bash build_hmc.sh
```
