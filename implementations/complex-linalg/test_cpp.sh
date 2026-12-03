#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tools=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
llvm="$tools/llvm/bin"
bash "$here/build.sh"
"$llvm/clang++" -std=c++17 -O1 -fno-vectorize -fno-slp-vectorize -I"$here/include" -emit-llvm -c "$here/test/cpp_application.cc" -o "$here/build/cpp_application.bc"
"$llvm/clang" -O1 -I"$here/include" -emit-llvm -c "$here/src/enzyme_rules.c" -o "$here/build/enzyme_rules.bc"
"$llvm/llvm-link" "$here/build/cpp_application.bc" "$here/build/enzyme_rules.bc" -o "$here/build/cpp_linked.bc"
"$llvm/opt" -load-pass-plugin="$tools/enzyme-build/Enzyme/FlangEnzyme-21.so" -passes=preserve-nvvm,enzyme,preserve-nvvm-end "$here/build/cpp_linked.bc" -o "$here/build/cpp_ad.bc" > "$here/results/cpp-ad.log" 2>&1
"$llvm/opt" -passes=verify -disable-output "$here/build/cpp_ad.bc"
"$llvm/llvm-dis" "$here/build/cpp_ad.bc" -o "$here/build/cpp_ad.ll"
"$llvm/clang++" -O2 -mllvm -enable-gvn-memdep=false -c "$here/build/cpp_ad.bc" -o "$here/build/cpp_ad.o"
g++ -std=c++17 -O2 -I"$here/include" "$here/test/cpp_main.cc" "$here/build/cpp_ad.o" -L"$here/build" -lsaiga_complex_linalg '-Wl,-rpath,$ORIGIN' -o "$here/build/test_cpp"
OPENBLAS_NUM_THREADS=1 "$here/build/test_cpp" | tee "$here/results/cpp.txt"
grep -qx CPP_PASS "$here/results/cpp.txt"
"$llvm/clang++" --version > "$here/results/llvm.txt"
git -C "$tools/Enzyme" rev-parse HEAD > "$here/results/enzyme-commit.txt"
