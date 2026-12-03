#!/usr/bin/env bash
# Build first; then run measurements sequentially, with no competing builds.
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
results=${CCS_TIMING_RESULTS:-$example_dir/build/timings}
mkdir -p "$results"
ulimit -s 262144
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ ${CCS_TIMING_SKIP_BUILD:-0} != 1 ]]; then
  for label in small medium; do
    if [[ $label == small ]]; then shape=4,4,2,4; else shape=8,8,4,8; fi
    for grid in 1,1,1 2,1,1 1,2,1 2,2,1; do
      build_dir="$example_dir/build/timing-$label-${grid//,/-}"
      CCS_SHAPE="$shape" CCS_GRID="$grid" CCS_QUIET_SOLVER=1 CCS_MPI_BUILD="$build_dir" \
        bash "$example_dir/build_mpi.sh" > "$results/build-$label-${grid//,/-}.log" 2>&1
    done
  done
fi
mpicc -O2 -Wall -Wextra -fPIC -shared "$example_dir/timing_support.c" -o "$example_dir/build/libccs_timing.so"
lscpu > "$results/cpu.txt"
mpiexec --version > "$results/mpi-version.txt"
# Reverse launch order on the second pass to expose time/order effects.
for run in 1 2; do
  if [[ $run == 1 ]]; then grids=(1-1-1 2-1-1 1-2-1 2-2-1); else grids=(2-2-1 1-2-1 2-1-1 1-1-1); fi
  for label in small medium; do
    for grid in "${grids[@]}"; do
      ranks=$(python3 -c 'import math,sys; print(math.prod(map(int,sys.argv[1].split("-"))))' "$grid")
      build_dir="$example_dir/build/timing-$label-$grid"
      cp "$build_dir/source-provenance.json" "$results/source-$label-$grid.json"
      timeout 300 mpiexec --map-by core --bind-to core --report-bindings -n "$ranks" \
        python3 "$example_dir/benchmark_mpi.py" \
        "$build_dir/CCS_QCD_Solver_Bench-r248/libccs_mpi.so" "$example_dir/build/libccs_timing.so" \
        "$results/$label-$grid-run$run.json" > "$results/$label-$grid-run$run.log" 2>&1
      echo "Timing validated: $label grid=$grid run=$run"
    done
  done
done
python3 "$example_dir/summarize_timings.py" "$results"
