#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
mkdir -p "$here/build" "$here/results"
blas=${SAIGA_BLAS_LIBRARY:-/lib64/libopenblas.so}
cxx=${CXX:-g++}
for unit in linalg native enzyme_runtime; do
  "$cxx" -std=c++17 -O2 -fPIC -Wall -Wextra -I"$here/include" -c "$here/src/$unit.cc" -o "$here/build/$unit.o"
done
"$cxx" -shared "$here/build/linalg.o" "$here/build/native.o" "$here/build/enzyme_runtime.o" "$blas" -o "$here/build/libsaiga_complex_linalg.so"
ldd "$here/build/libsaiga_complex_linalg.so" > "$here/results/linked-libraries.txt"
