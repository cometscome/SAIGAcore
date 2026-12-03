#!/usr/bin/env bash
# Linux x86_64; network required on first installation. Existing prefixes are not overwritten.
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
root=${SAIGA_FORTRAN_TOOLS:?Set SAIGA_FORTRAN_TOOLS to an absolute toolchain directory}
[[ "$root" == /* ]] || { echo 'Use an absolute toolchain path' >&2; exit 1; }
command -v micromamba >/dev/null
command -v cmake >/dev/null
command -v c++ >/dev/null
mkdir -p "$root"
if [[ ! -x "$root/llvm/bin/flang" ]]; then
 micromamba create -y -p "$root/llvm" -f "$here/toolchain-linux-64.lock"
fi
if [[ ! -d "$root/Enzyme" ]]; then
 git clone https://github.com/EnzymeAD/Enzyme.git "$root/Enzyme"
fi
revision=6d31bfedec0202322bb29e7f3130817680bac66c
if [[ $(git -C "$root/Enzyme" rev-parse HEAD) != "$revision" ]]; then
 [[ -z $(git -C "$root/Enzyme" status --porcelain) ]] || { echo 'Enzyme checkout is modified' >&2; exit 1; }
 git -C "$root/Enzyme" checkout --detach "$revision"
fi
cmake -S "$root/Enzyme/enzyme" -B "$root/enzyme-build" -G Ninja \
 -DCMAKE_MAKE_PROGRAM="$root/llvm/bin/ninja" -DCMAKE_BUILD_TYPE=Release \
 -DLLVM_DIR="$root/llvm/lib/cmake/llvm" -DCMAKE_Fortran_COMPILER="$root/llvm/bin/flang" \
 -DENZYME_CLANG=OFF -DENZYME_MLIR=OFF -DENZYME_FLANG=ON -DENZYME_FORTRAN=ON \
 -DENZYME_ENABLE_TESTS=OFF
cmake --build "$root/enzyme-build" --target FlangEnzyme-21 EnzymeFortran -j "${BUILD_JOBS:-2}"
