#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
: "${SCALAPACK_LIBRARY:?Set SCALAPACK_LIBRARY to the compatible LP64 ScaLAPACK shared library}"
scalapack=$SCALAPACK_LIBRARY
blas=${SAIGA_BLAS_LIBRARY:-/lib64/libopenblas.so}
mkdir -p "$here/build" "$here/results"
for unit in distributed runtime; do
 mpicxx -std=c++17 -O2 -g -fPIC -Wall -Wextra -DOMPI_SKIP_MPICXX -I"$here/include" -c "$here/src/$unit.cc" -o "$here/build/$unit.o"
done
mpicxx -shared "$here/build/distributed.o" "$here/build/runtime.o" -Wl,--no-as-needed "$blas" -Wl,--as-needed "$scalapack" -Wl,-rpath,"$(dirname "$scalapack")" -o "$here/build/libsaiga_mpi_linalg.so"
ldd "$here/build/libsaiga_mpi_linalg.so" > "$here/results/linked-libraries.txt"
