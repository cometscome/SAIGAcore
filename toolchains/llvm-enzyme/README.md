# Pinned LLVM / Enzyme setup for synthetic examples

This reusable Linux x86_64 setup contains no external application source.
It installs Flang/LLVM 21.1.8 from the explicit lockfile and builds the Enzyme
LLVM pass and Fortran modules at revision
`6d31bfedec0202322bb29e7f3130817680bac66c`.

Requires micromamba, CMake, a C++ compiler, Git and network access. Use a separate
toolchain directory; the setup does not install system-wide or change global
compiler settings. An existing modified Enzyme checkout is rejected.

```sh
SAIGA_FORTRAN_TOOLS=/tmp/saiga-fortran-tools bash toolchains/llvm-enzyme/setup.sh
bash examples/inverse-quadratic-fortran/build.sh
bash examples/complex-blas-fortran/build.sh
```

Compilation and dependency installation can take time. The synthetic examples
record their own tested toolchain and limits. A matching compiler version is not
by itself application or MPI-AD conformance. This extraction relocates the setup;
no dependency reinstall is implied by the documentation update.
