#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$here"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
bash ../complex-linalg/build.sh
bash build_test.sh
bash build_fortran.sh
bash build_rsvd.sh
mpicxx -std=c++17 -O2 -DOMPI_SKIP_MPICXX -Iinclude -I../complex-linalg/include test/contracts.cc build/ad.o -Lbuild -lsaiga_mpi_linalg -L../complex-linalg/build -lsaiga_complex_linalg -Wl,-rpath,"$here/build:$here/../complex-linalg/build" -o build/test_contracts
bash run_tests.sh
python3 record_provenance.py
