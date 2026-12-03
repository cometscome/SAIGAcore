#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
bash "$here/../complex-linalg/build.sh"
mkdir -p "$here/results"
OPENBLAS_NUM_THREADS=1 julia --project="${SAIGA_JULIA_PROJECT:-$here/../../validation}" "$here/test/runtests.jl" | tee "$here/results/test.txt"
grep -qx JULIA_PASS "$here/results/test.txt"
