#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tools=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
llvm="$tools/llvm/bin"
"$llvm/clang++" -std=c++17 -O1 -fno-vectorize -fno-slp-vectorize -I"$here/include" -emit-llvm -c "$here/test/rsvd_application.cc" -o "$here/build/rsvd.bc"
"$llvm/llvm-link" "$here/build/rsvd.bc" "$here/build/rules.bc" -o "$here/build/rsvd_linked.bc"
"$llvm/opt" -load-pass-plugin="$tools/enzyme-build/Enzyme/FlangEnzyme-21.so" -passes=preserve-nvvm,enzyme,preserve-nvvm-end "$here/build/rsvd_linked.bc" -o "$here/build/rsvd_ad.bc" > "$here/results/rsvd-ad.log" 2>&1
"$llvm/opt" -passes=verify -disable-output "$here/build/rsvd_ad.bc"
"$llvm/clang++" -O2 -mllvm -enable-gvn-memdep=false -c "$here/build/rsvd_ad.bc" -o "$here/build/rsvd_ad.o"
mpicxx -std=c++17 -O2 -DOMPI_SKIP_MPICXX -I"$here/include" -I"$here/../complex-linalg/include" "$here/test/rsvd_test.cc" "$here/build/rsvd_ad.o" "$here/build/ad.o" -L"$here/build" -lsaiga_mpi_linalg -L"$here/../complex-linalg/build" -lsaiga_complex_linalg -Wl,-rpath,"$here/build:$here/../complex-linalg/build" -o "$here/build/test_rsvd"
