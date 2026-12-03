# Fortran complex BLAS reverse-mode experiment

A small generic example of external BLAS rules for Flang/Enzyme, validated on
2026-12-03. This is an experimental Fortran/C binding, independent of the Julia
`SAIGAComplexBLAS` package. No application-specific derivative is installed.

For 2-by-2 complex FP64 matrices, the application computes

```
C_new = alpha * op(A) * op(B) + beta * C_old
L = sum(abs(C_new)**2)
```

`op` is identity, transpose or conjugate transpose. Enzyme differentiates the
ordinary Fortran loss; an explicit operation-level rule supplies the derivative
of the native complex GEMM. Both the primal and reverse matrix products call
OpenBLAS `zgemm_`. No conversion to four real GEMMs is used.

## How it connects

The application keeps its usual call:

```fortran
use saiga_complex_blas, only: zgemm
! ...
call zgemm(ta,tb,2,2,2,alpha,a,2,b,2,beta,c,2)
```

The module provides a BLAS-shaped interface and packs fixed structural metadata
for a `bind(C)` operation boundary. `rules.c` registers its augmented forward
and reverse functions with Enzyme. `runtime.c`, compiled separately to native
code, implements that boundary and calls the actual external BLAS library.
The original application loss source is shared between raw and supported builds;
a preprocessor flag changes only the module import. The numerical formula and
GEMM arguments are the same.

The module import **also requires** the matching runtime and registration code
in the compiler/linker pipeline. It is not a drop-in runtime loading mechanism
for an arbitrary precompiled Fortran library. Julia's `using SAIGAComplexBLAS`
does not register rules with this standalone LLVM/Fortran compiler.

## Reproduce

From this example directory:

```sh
bash build.sh
SAIGA_CHECK_LIMITATIONS=1 bash build.sh
```

`SAIGA_FORTRAN_TOOLS` selects the toolchain installation; its default matches
the workspace's existing Fortran experiments. `SAIGA_BLAS_LIBRARY` selects the
native **LP64** OpenBLAS shared library (default `/lib64/libopenblas.so`). Follow
the existing [toolchain setup](../ltk-fortran-enzyme/toolchain/setup.sh) if those
tools are not installed. No external application source is needed by this example.

Tested tools:

- Flang/LLVM 21.1.8.
- Enzyme commit `6d31bfedec0202322bb29e7f3130817680bac66c`.
- OpenBLAS 0.3.21, LP64, single threaded, native `zgemm_` symbol.
- Flang `-O1 -flto` frontend, linked bitcode and
  `preserve-nvvm,enzyme,preserve-nvvm-end`, then verified derivative IR compiled
  by Clang at `-O2 -mllvm -enable-gvn-memdep=false`. The native rule/runtime
  is compiled at `-O2`. Only GVN's affected memory-dependence path is disabled;
  no mathematical code, activity, or derivative IR is rewritten.

The official [Fortran guide](https://enzyme.mit.edu/getting_started/FortranGuide/)
and [custom-rule calling convention](https://enzyme.mit.edu/getting_started/CallingConvention/)
describe the backend mechanisms. The pinned executable tests determine what
this particular binding actually supports.

## Evidence

[Recorded test output](results/test.txt) and [machine-readable evidence](results/summary.json):

- All 9 `N/T/C` flag pairs, each with beta equal to zero, one or a nonreal value:
  27 composition cases.
- Independent scalar-loop primal reference: maximum error
  `6.661338147750939e-16`.
- Central finite differences in all real/imaginary coordinates of A, B,
  incoming C, alpha and beta: 756 coordinate checks, step `1e-6`, maximum error
  `5.152360760263264e-10`, tolerance `2e-8`.
- Nonzero A/B/coefficient cotangent baselines and repeated calls.
- Nonzero cotangent seed for the mutated output C. Finite differences include
  `Re(sum(conj(seed)*C_new))`, so this tests the intended output-seed semantics.
- A-only activity, keeping B/alpha/beta fixed and C's workspace active.
- Later overwrites of A/B/alpha/beta, checked against the original gradients.
  The rule owns snapshots used in reverse.
- The runtime object has an unresolved `zgemm_` reference, and the executable
  links the native OpenBLAS library. Enzyme never receives the runtime or BLAS
  bodies, so this is not successful differentiation via BLAS bitcode substitution.

The raw build is a retained negative test. It fails with:

```
Complex inputs not yet supported in reverse mode for BLAS calls
```

See [raw diagnostic](results/raw-failure.txt). A backend version that accepts
this raw call must be numerically validated before retiring the workaround.

## Derivative and state contract

With `X=op(A)`, `Y=op(B)` and complex cotangent G under the real inner product:

```
dX += conj(alpha) * G * Y^H
dY += conj(alpha) * X^H * G
dalpha += sum(conj(X*Y) * G)
dbeta  += sum(conj(C_old) * G)
dC_old = conj(beta) * G
```

Map dX/dY back through the corresponding identity/transpose/adjoint. A complex
cotangent means `dL/dRe(z) + i*dL/dIm(z)`. The old-C cotangent is consumed and
replaced; it is explicitly cleared for beta=0. A/B and scalar gradients add to
existing baselines. No entire-loss derivative is handwritten.

The pinned backend's custom-rule adaptation represents a static constant
pointer argument by passing the primal pointer in its shadow position. The
rule recognizes exact pointer identity as inactive and never writes through
it. This is not permission for an active user shadow to alias primal storage.
All active shadows must be separate, with destination shadows active. Partial
overlap and mutually overlapping active shadows are rejected. Structural
integer metadata has no numerical cotangent. Allocation and tape copies are
used; there is no allocation-free or performance claim.

## Limits and preserved compiler failures

This is a bounded CPU, first-order, real-loss, complex FP64, width-one fixture.
The Fortran/C/BLAS ABI is pinned: 32-bit integers, column-major arrays, complex
double pairs, and the tested trailing character-length ABI. The native helper
checks positive extents/strides at most 1024 and BLAS leading dimensions, but
only the 2-by-2 composition is validated here. Read-only sharing, noncontiguous
Fortran sections, general descriptors, other shapes, empty matrices, complex
FP32, dotc, other BLAS/LAPACK, GPU, MPI, higher derivatives and other compilers
remain unvalidated. Arbitrary overlapping outputs are rejected. Do not install
this prototype as a process-wide replacement for BLAS.

Two additional compiler limitations are retained by
`SAIGA_CHECK_LIMITATIONS=1`; statuses are in
[compiler-limitations.txt](results/compiler-limitations.txt), with full local
logs in `results/`:

1. Unmodified LLVM 21.1.8 fails at `-O2` (exit 254). Per-pass verification
   identifies GVN as the first pass producing cross-function instruction
   references; ADCE subsequently crashes. The root cause is the upstream
   MemDep bug fixed by LLVM #223456. The successful path now uses `-O2` with
   `-enable-gvn-memdep=false`, and all 756 coordinate checks pass. This is a
   targeted workaround, not a patched LLVM installation. See the
   [cause analysis and standalone reproducer](optimizer-repro/README.md).
2. Replacing the later nonzero operand overwrites by zero assignments causes
   Enzyme to reject the resulting `llvm.memset` because it cannot deduce its
   type (exit 1). The successful saved-state test uses nonzero overwrites. This
   does not establish general support for zeroing opaque complex arrays. No
   broad type-metadata rewrite is used to conceal that failure.

These limitations belong to the tested compiler/binding combination. The
mathematical complex GEMM reverse rule is not specific to Julia or Fortran.
