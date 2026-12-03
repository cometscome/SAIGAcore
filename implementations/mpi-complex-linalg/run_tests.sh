#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$here"
rm -f results/validation.json
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mpi=${MPIEXEC:-mpirun}
julia=${JULIA:-julia}
project=${SAIGA_JULIA_PROJECT:-$here/../../validation}
for np in 1 2 4; do
 "$mpi" -np "$np" ./build/test > "results/cpp-$np.log" 2>&1
 grep -qx MPI_CPP_PASS "results/cpp-$np.log"
 "$mpi" -np "$np" ./build/test_fortran > "results/fortran-$np.log" 2>&1
 grep -qx MPI_FORTRAN_PASS "results/fortran-$np.log"
 "$mpi" -np "$np" ./build/test_rsvd > "results/rsvd-$np.log" 2>&1
 grep -qx MPI_RSVD_PASS "results/rsvd-$np.log"
 "$mpi" -np "$np" ./build/test_contracts > "results/contracts-$np.log" 2>&1
 grep -q '^MPI_CONTRACTS_PASS' "results/contracts-$np.log"
 "$mpi" -np "$np" "$julia" --startup-file=no --project="$project" julia/test.jl > "results/julia-$np.log" 2>&1
 grep -qx MPI_JULIA_PASS "results/julia-$np.log"
 echo "MPI C++/Julia/Fortran + RSVD/contracts passed: $np ranks"
done
for lang in cpp fortran rsvd; do
 exe=test; marker=MPI_CPP_PASS
 if [[ $lang == fortran ]]; then exe=test_fortran; marker=MPI_FORTRAN_PASS; fi
 if [[ $lang == rsvd ]]; then exe=test_rsvd; marker=MPI_RSVD_PASS; fi
 "$mpi" -np 4 "./build/$exe" reordered > "results/$lang-4-reordered.log" 2>&1
 grep -qx "$marker" "results/$lang-4-reordered.log"
done
"$mpi" -np 4 ./build/test reordered row > results/cpp-4-row.log 2>&1
grep -qx MPI_CPP_PASS results/cpp-4-row.log
python3 compare.py
python3 test_compare.py
