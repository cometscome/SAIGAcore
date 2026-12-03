# Complex linear algebra: shared first-order rules

Optional package-independent complex128 rules for matrix multiplication, the Q
output of thin QR, and thin SVD. C++, Julia and Fortran bindings execute real
Enzyme forward/reverse differentiation of ordinary loss functions. The primitive
JVP/VJP kernels are explicit mathematical rules; Enzyme differentiates surrounding
conjugation, index manipulations, scaling and composition. No application AD
implementation is imported.

This is a serial CPU companion, separate from the distributed SAIGA runtime.
For block-cyclic distributed operations, use the optional
[MPI complex companion](../mpi-complex-linalg/README.md), with its separate
ownership, collective, memory and tested-backend contract.
It does not register replacements for arbitrary package methods or LAPACK names.
Calling a supported SAIGA boundary opts into its contract. The existing
[Julia complex BLAS companion](../julia-complex-blas/README.md) remains useful for
native Julia BLAS.gemm!/dotc calls, coefficients and layouts in its own scope.

## Supported operations and derivative domain

| Boundary | Primal | Forward | Reverse |
| --- | --- | --- | --- |
| `saiga_zmatmul(m,n,k,A,B,C)` | `C = A B` | `dC = dA B + A dB` | `barA += barC Bᴴ`, `barB += Aᴴ barC` |
| `saiga_zqr_q(m,n,A,Q)` | thin Q, `m >= n` | real-diagonal QR gauge | adjoint of the same Q rule |
| `saiga_zsvd(m,n,A,U,s,Vh)` | thin `U diag(s) Vh` | complex rotations, diagonal phase and rectangular complements | adjoint for phase-invariant losses |

A contraction becomes matrix multiplication only after the application supplies
correct axis grouping/permutations. Conjugation stays explicit. Arbitrary tensor
objects, strides or contraction conventions are not inferred. `bilinear_jvp`
also accepts an application-owned bilinear contraction callback; it does not
supply that callback's reverse rule. Use matmul or an explicit adjoint contraction
boundary for reverse composition.

Arrays are compact column-major, disjoint owned/borrowed live buffers, complex
pairs of 64-bit reals; singular values are real64. The caller proves allocation
extent, alignment, lifetime and LP64 BLAS/LAPACK compatibility. Positive extents
are required. The library is dynamically sized; small fixed buffers in synthetic
tests are not a library limit. The C++ `View` mathematical API can act on supplied
factors from another backend, provided their gauge/domain agrees.

Use the real-loss convention `g = dL/dRe(A) + i dL/dIm(A)`:
`dL = Re sum(conj(g) * dA)`. This is real differentiation of complex arrays,
including non-holomorphic conjugations, with no extra factor of two.

QR requires full column rank and real R diagonal (the local LAPACK gauge).
Only Q is exposed as a differentiable output: this is not a full `(Q,R)` rule.
The minimum diagonal magnitude relative to maximum R entry must exceed `1e-10`.
This numerical check is a bounded acceptance policy, not a condition-number proof.

SVD requires positive, descending singular values with `smin/smax > 1e-10`
and all normalized squared gaps greater than `1e-9`. Orthogonality/gauge
checks use `1e-8`. The tangent chooses zero diagonal right-factor rotation;
it need not equal a vendor's derivative of individual raw factor phases.
Supported losses annihilate simultaneous U/V column phase: the reverse rule
checks `Im diag(Uᴴ barU + Vᴴ barV) = 0` within scaled tolerance. Reconstruction,
weighted invariant products and singular-value losses are examples. Arbitrary
phase-sensitive losses are rejected. Degenerate spectra, null singular values,
QR sign changes, changing truncation rank and higher derivatives need additional
rules; no denominator clipping is used. Some invariant clustered maps can be
differentiable even when this simple-spectrum implementation rejects them.

## Ownership, mutation and errors

The `_checked` C API in [linalg_c.h](include/saiga/linalg_c.h) returns zero on
success and an error otherwise (`saiga_linalg_last_error`). It validates before
committing outputs. Mathematical VJP outputs overwrite *contribution* buffers.
The Enzyme binding saves owned snapshots during augmented forward, adds those
contributions to input-shadow baselines, clears overwritten output shadows, and
releases its tape exactly once in reverse. Later mutation of primal inputs or
factors therefore does not invalidate reverse. This uses tape copies and temporary
allocations; there is no allocation-free or optimized-adjoint performance claim.
Native primals use OpenBLAS/LAPACK; shared tangent/adjoint algebra uses C++ loops.

Raw void Enzyme boundaries abort with a diagnostic on unsupported inputs. Use
the checked interface (as Julia does) where recoverable errors are required.
Shadow aliases, output aliases and mismatched Julia shadow shapes are rejected.
The LLVM custom-rule ABI uses equal primal/shadow input pointers as the sentinel
for a *statically constant* argument. A raw caller must not pass the same storage
as an active input and its shadow; this is indistinguishable at that ABI boundary.
Use disjoint active storage. Batch modes and runtime-activity configurations are
outside the tested LLVM binding. Julia explicitly checks annotated storage and
rejects aliased active arguments.

## Build and use

```sh
bash implementations/complex-linalg/build.sh
bash implementations/complex-linalg/test_cpp.sh
OPENBLAS_NUM_THREADS=1 python3 implementations/complex-linalg/test/numerical.py
bash implementations/fortran-complex-linalg/test.sh
bash implementations/julia-complex-linalg/test.sh
```

Run from the repository root. Native build needs C++17 and LP64 OpenBLAS with
LAPACK; override `CXX` and `SAIGA_BLAS_LIBRARY` if needed. LLVM tests use
`SAIGA_FORTRAN_TOOLS` (default `/tmp/saiga-fortran-tools`) containing LLVM/Flang21,
Enzyme plugin and Fortran modules. Julia test uses the repository's pinned
validation project or `SAIGA_JULIA_PROJECT`; instantiate it in an appropriate
writable depot first. Tests do not change global Julia preferences.

- [C API](include/saiga/linalg_c.h), [C++ mathematical API](include/saiga/linalg.hpp).
- [LLVM registrations](src/enzyme_rules.c): link this bitcode with application
  bitcode **before** the Enzyme pass; link the native library afterward.
  `test_cpp.sh` is the complete executable build recipe. Integer arguments in
  this revision's custom ABI have duplicated slots; do not guess the signature.
- [Julia binding](../julia-complex-linalg/README.md).
- [Fortran binding](../fortran-complex-linalg/README.md).

The C++ test includes an operator supplied by `apply(X)` and `adjoint_apply(X)`
with active left/right parameter arrays. A fixed complex sketch builds Q,
`B=(Aᴴ Q)ᴴ`, a small SVD, and a truncated invariant loss, without constructing A
on the differentiated path. Both callback captures, including a static-constant
right capture, are tested. A separate dense oracle checks the primal fixture.
This is pathwise differentiation with the sample fixed, not a derivative of a
random expectation or direct AD of arbitrary external tensor classes.

On the recorded Enzyme revision, leaving the mixed-pointer callback object across
an uninlined call corrupts a constant captured input during partial reverse.
The fixture therefore uses `always_inline` on these small callback bodies so
Enzyme sees separate array arguments. This is a scoped frontend adaptation;
it is not a requirement on the mathematical rules or proof about other callback
types/backends. [The failing log](results/callback-noinline-failure.txt) is retained.
It can be reproduced by compiling the fixture with `-DSAIGA_CALLBACK_INLINE=`
in `test_cpp.sh`'s application compilation. Revalidate input preservation after
compiler upgrades; the default fixture passes all checks.

## Recorded verification

The committed result files identify the actual tested environment and errors;
rerun scripts for fresh evidence. Numerical tests compare independent NumPy
primals, full real/imaginary finite differences, JVP/VJP duality, pure complex
phase response and tall/wide complements. Rejections cover deficient QR, nonreal
R diagonal, tied/zero singular values, phase-sensitive seeds, aliases and NaNs.

C++: six composition cases, 360 real/imaginary coordinate checks, nonunit seed,
zero direction, repeated accumulation, constant input preservation and saved
input/factor mutation for all three primitive tapes. Julia and Fortran: five
composition cases and 300 coordinate checks each; actual Enzyme forward/reverse,
partial activity, baselines, repeated calls and zero directions. Julia also
checks direct split tapes, primitive reference values and reject-before-mutation.
Fortran uses the same tested native tape runtime; its root output seed is checked
for consumption. Successful completion tokens are required because a mismatched
Fortran/LAPACK ABI can otherwise stop with exit code zero.

Evidence: [mathematical tests](results/numerical.json), [C++](results/cpp.txt),
[Julia](../julia-complex-linalg/results/test.txt),
[Fortran](../fortran-complex-linalg/results/test.txt).
No MPI/GPU, distributed reductions, second-order AD, arbitrary raw-vector gauge,
large-scale performance or formal correctness claim follows from these tests.
