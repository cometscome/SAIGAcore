#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tools=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
llvm="$tools/llvm/bin"
mkdir -p "$here/build/fortran"
cd "$here/build/fortran"
"$llvm/flang" -O1 -flto -c "$here/fortran/saiga_mpi_complex_linalg.f90" -o binding.bc
"$llvm/flang" -O1 -flto -I . -I"$tools/enzyme-build/modules" -c "$here/fortran/application.f90" -o application.bc
"$llvm/llvm-link" binding.bc application.bc "$here/build/rules.bc" -o linked.bc
"$llvm/opt" -load-pass-plugin="$tools/enzyme-build/Enzyme/FlangEnzyme-21.so" -passes=preserve-nvvm,enzyme,preserve-nvvm-end linked.bc -o ad.bc > "$here/results/fortran-ad.log" 2>&1
"$llvm/opt" -passes=verify -disable-output ad.bc
"$llvm/clang" -O2 -mllvm -enable-gvn-memdep=false -c ad.bc -o ad.o
mpicxx -std=c++17 -O2 -DOMPI_SKIP_MPICXX '-DSAIGA_TEST_PASS="MPI_FORTRAN_PASS"' -I"$here/include" -I"$here/../complex-linalg/include" -c "$here/test/test.cc" -o driver.o
# The fixture uses bind(C), scalar arithmetic and explicit-size arrays; no
# Fortran runtime symbols are needed. Link with the MPI provider's compiler.
mpicxx driver.o ad.o -L"$here/build" -lsaiga_mpi_linalg -L"$here/../complex-linalg/build" -lsaiga_complex_linalg "${SAIGA_BLAS_LIBRARY:-/lib64/libopenblas.so}" -Wl,-rpath,"$here/build:$here/../complex-linalg/build" -o "$here/build/test_fortran"
