#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
export OPENBLAS_NUM_THREADS=1
mkdir -p "$example_dir/build"
for grid in 1,1,1 2,1,1 1,2,1 2,2,1; do
  build_dir="$example_dir/build/mpi-${grid//,/-}"
  CCS_GRID="$grid" CCS_MPI_BUILD="$build_dir" bash "$example_dir/build_mpi.sh" > "$example_dir/build/mpi-${grid//,/-}-build.log" 2>&1
  ranks=$(python3 -c 'import math,sys; print(math.prod(map(int,sys.argv[1].split(","))))' "$grid")
  timeout 180 mpiexec --oversubscribe -n "$ranks" python3 "$example_dir/validate_mpi.py" \
    "$build_dir/CCS_QCD_Solver_Bench-r248/libccs_mpi.so" "$build_dir/validation.json" \
    > "$build_dir/validation.log" 2>&1
done
python3 "$example_dir/compare_decompositions.py" "$example_dir/build"
