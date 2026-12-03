#!/usr/bin/env bash
set -euo pipefail
ulimit -c 0
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
llvm="$tool_root/llvm/bin"
plugin="$tool_root/enzyme-build/Enzyme/FlangEnzyme-21.so"
blas=${SAIGA_BLAS_LIBRARY:-/lib64/libopenblas.so}
mkdir -p "$example_dir/results"
cd "$example_dir/results"
"$llvm/flang" --version > compiler.txt
git -C "$tool_root/Enzyme" rev-parse HEAD > enzyme-commit.txt
# Native Fortran BLAS call, without the optional import: retain the raw failure.
"$llvm/flang" -O1 -flto -cpp -c "$example_dir/application.f90" -o raw-application.bc
"$llvm/flang" -O1 -flto -I . -I "$tool_root/enzyme-build/modules" -c "$example_dir/probe.f90" -o raw-probe.bc
"$llvm/llvm-link" raw-application.bc raw-probe.bc -o raw.bc
if "$llvm/opt" -load-pass-plugin="$plugin" -passes=preserve-nvvm,enzyme,preserve-nvvm-end \
    raw.bc -o raw-ad.bc > raw-ad.log 2>&1; then
  echo 'Raw backend now accepts this call: validate it before claiming the rule remains necessary.' >&2
  exit 1
fi
grep -q 'Complex inputs not yet supported in reverse mode for BLAS calls' raw-ad.log
cp raw-ad.log raw-failure.txt
# Optional source-level import retains the application's ordinary zgemm call.
"$llvm/flang" -O1 -flto -c "$example_dir/saiga_complex_blas.f90" -o binding.bc
"$llvm/flang" -O1 -flto -cpp -DSAIGA_COMPLEX_BLAS -I . -c "$example_dir/application.f90" -o application.bc
"$llvm/flang" -O1 -flto -I . -I "$tool_root/enzyme-build/modules" -c "$example_dir/test.f90" -o test.bc
"$llvm/clang" -O1 -emit-llvm -c "$example_dir/rules.c" -o rules.bc
"$llvm/llvm-link" binding.bc application.bc test.bc rules.bc -o linked.bc
"$llvm/opt" -load-pass-plugin="$plugin" -passes=preserve-nvvm,enzyme,preserve-nvvm-end \
  linked.bc -o ad.bc > ad.log 2>&1
"$llvm/opt" -passes=verify -disable-output ad.bc
"$llvm/clang" -O2 -Wall -Wextra -c "$example_dir/runtime.c" -o runtime.o
# LLVM 21.1.8 has the upstream MemDep bug fixed by LLVM #223456.
# Retain -O2; disable only GVN's affected MemoryDependenceAnalysis path.
"$llvm/opt" -passes='default<O2>' -enable-gvn-memdep=false -verify-each ad.bc -o verified-o2.bc
"$llvm/clang" -O2 -mllvm -enable-gvn-memdep=false -c ad.bc -o ad.o
"$llvm/flang" ad.o runtime.o "$blas" -o test
OPENBLAS_NUM_THREADS=1 ./test | tee test.txt
ldd ./test > linked-libraries.txt
nm -u runtime.o > native-symbols.txt
# Optional, reproducible compiler diagnostics; these do not replace the passing tests.
if [[ ${SAIGA_CHECK_LIMITATIONS:-0} == 1 ]]; then
  set +e
  "$llvm/flang" -O2 -flto -fuse-ld="$llvm/ld.lld" ad.bc runtime.o "$blas" -o optimized-test > optimized.log 2>&1
  optimized_status=$?
  set -e
  echo "optimized_build_exit=$optimized_status" > compiler-limitations.txt
  if [[ $optimized_status == 0 ]]; then OPENBLAS_NUM_THREADS=1 ./optimized-test >> compiler-limitations.txt; fi
  "$llvm/flang" -O1 -flto -cpp -DSAIGA_COMPLEX_BLAS -DZERO_OVERWRITE -I . \
    -c "$example_dir/application.f90" -o zero-application.bc
  "$llvm/llvm-link" binding.bc zero-application.bc test.bc rules.bc -o zero-linked.bc
  set +e
  "$llvm/opt" -load-pass-plugin="$plugin" -passes=preserve-nvvm,enzyme,preserve-nvvm-end \
    zero-linked.bc -o zero-ad.bc > zero-overwrite-ad.log 2>&1
  zero_status=$?
  set -e
  echo "zero_overwrite_ad_exit=$zero_status" >> compiler-limitations.txt
  if [[ $zero_status == 0 ]]; then
    "$llvm/clang" -O0 -c zero-ad.bc -o zero-ad.o
    "$llvm/flang" zero-ad.o runtime.o "$blas" -o zero-test
    OPENBLAS_NUM_THREADS=1 ./zero-test >> compiler-limitations.txt
  fi
fi
