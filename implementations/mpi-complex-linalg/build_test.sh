#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tools=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
llvm="$tools/llvm/bin"
bash "$here/build.sh"
for unit in application; do
 "$llvm/clang++" -std=c++17 -O1 -fno-vectorize -fno-slp-vectorize -I"$here/include" -emit-llvm -c "$here/test/$unit.cc" -o "$here/build/$unit.bc"
done
"$llvm/clang" -O1 -I"$here/include" -emit-llvm -c "$here/src/rules.c" -o "$here/build/rules.bc"
"$llvm/llvm-link" "$here/build/application.bc" "$here/build/rules.bc" -o "$here/build/linked.bc"
"$llvm/opt" -load-pass-plugin="$tools/enzyme-build/Enzyme/FlangEnzyme-21.so" -passes=preserve-nvvm,enzyme,preserve-nvvm-end "$here/build/linked.bc" -o "$here/build/ad.bc" > "$here/results/ad.log" 2>&1
"$llvm/opt" -passes=verify -disable-output "$here/build/ad.bc"
"$llvm/clang++" -O2 -mllvm -enable-gvn-memdep=false -c "$here/build/ad.bc" -o "$here/build/ad.o"
mpicxx -std=c++17 -O2 -g -DOMPI_SKIP_MPICXX -I"$here/include" -I"$here/../complex-linalg/include" "$here/test/test.cc" "$here/build/ad.o" -L"$here/build" -lsaiga_mpi_linalg -L"$here/../complex-linalg/build" -lsaiga_complex_linalg -Wl,-rpath,"$here/build:$here/../complex-linalg/build" -o "$here/build/test"
