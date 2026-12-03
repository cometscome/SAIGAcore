#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
build_dir=${CCS_BUILD:-$example_dir/build}
fc="$tool_root/llvm/bin/flang"
cd "$build_dir/CCS_QCD_Solver_Bench-r248"
gcc -O2 -fPIC -c "$example_dir/memory_counter.c" -o memory_counter.o
for variant in wilson clover; do
  "$fc" -shared -fPIC -flto -fuse-ld="$tool_root/llvm/bin/ld.lld" \
    "$variant-ad.o" "$variant-solver.o" comlib.o lattice_class.o ccs_qcd_solver_bench_class.o memory_counter.o \
    -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=free \
    -o "libccs_$variant-memory.so"
  OPENBLAS_NUM_THREADS=1 python3 "$example_dir/profile_memory.py" \
    "./libccs_$variant-memory.so" "../$variant-memory.json" > "$variant-memory.log" 2>&1
done
