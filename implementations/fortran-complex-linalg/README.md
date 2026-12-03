# Fortran complex linear algebra binding

`saiga_complex_linalg.f90` exports bind(C) interfaces for `saiga_zmatmul`,
`saiga_zqr_q`, and `saiga_zsvd`. Integer dimensions are `integer(c_int), value`,
complex buffers use `complex(c_double_complex)` and singular values use
`real(c_double)`. Compact column-major live storage is required. Assumed-size
interfaces do not validate actual allocation lengths: the caller proves those.

Read the [shared contract](../complex-linalg/README.md) for mathematical scope,
gauge, shapes, aliasing, snapshots and reverse accumulation/seed consumption.
The registered void boundary stops on errors. Recoverable integrations can
bind the `_checked` functions from the shared C header before differentiation.
This module does not transparently replace Fortran `matmul` or arbitrary LAPACK
symbols. Tensor packing/conjugation and application state remain caller-owned.

Compile the module and application to bitcode, link the shared
`complex-linalg/src/enzyme_rules.c` registration bitcode, run Enzyme, and link
its generated object to `libsaiga_complex_linalg` and LP64 OpenBLAS. The complete
recipe is [test.sh](test.sh). Native ordinary expressions surrounding the three
boundaries are differentiated by Enzyme, including complex conjugation.

```fortran
use iso_c_binding
use saiga_complex_linalg
! Given A(m,k), B(k,n), C(m,n) of complex(c_double_complex):
call saiga_zmatmul(m,n,k,a,b,c)
```

From repository root: `bash implementations/fortran-complex-linalg/test.sh`.
Use `SAIGA_FORTRAN_TOOLS` to locate LLVM/Flang21 and matching Enzyme modules/plugin.
The recipe includes the previously scoped LLVM21 GVN MemDep workaround;
reassess it when updating LLVM. [Results](results/test.txt) require FORTRAN_PASS,
not only a zero exit status. [Tests](test/test.f90) cover actual forward/reverse
AD of product, QR, tall/wide SVD and a composed QR/SVD loss, all real/imaginary
coordinates, partial activity, nonunit seed, accumulation and constant inputs.
