#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
common="$here/../complex-linalg"
tools=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
llvm="$tools/llvm/bin"
bash "$common/build.sh"
mkdir -p "$here/build" "$here/results"
cd "$here/build"
"$llvm/flang" -O1 -flto -c "$here/saiga_complex_linalg.f90" -o binding.bc
"$llvm/flang" -O1 -flto -I . -c "$here/test/application.f90" -o application.bc
"$llvm/flang" -O1 -flto -I . -I "$tools/enzyme-build/modules" -c "$here/test/test.f90" -o test.bc
"$llvm/clang" -O1 -I"$common/include" -emit-llvm -c "$common/src/enzyme_rules.c" -o rules.bc
"$llvm/llvm-link" binding.bc application.bc test.bc rules.bc -o linked.bc
"$llvm/opt" -load-pass-plugin="$tools/enzyme-build/Enzyme/FlangEnzyme-21.so" -passes=preserve-nvvm,enzyme,preserve-nvvm-end linked.bc -o ad.bc > "$here/results/ad.log" 2>&1
"$llvm/opt" -passes=verify -disable-output ad.bc
"$llvm/clang" -O2 -mllvm -enable-gvn-memdep=false -c ad.bc -o ad.o
"$llvm/flang" ad.o -L"$common/build" -lsaiga_complex_linalg "${SAIGA_BLAS_LIBRARY:-/lib64/libopenblas.so}" -lstdc++ -Wl,-rpath,"$common/build" -o test
OPENBLAS_NUM_THREADS=1 ./test | tee "$here/results/test.txt"
grep -qx FORTRAN_PASS "$here/results/test.txt"
"$llvm/flang" --version > "$here/results/compiler.txt"
git -C "$tools/Enzyme" rev-parse HEAD > "$here/results/enzyme-commit.txt"
