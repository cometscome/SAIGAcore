#!/usr/bin/env bash
# Network access is required. All installed files stay below SAIGA_FORTRAN_TOOLS.
set -euo pipefail
test_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
enzyme_revision=6d31bfedec0202322bb29e7f3130817680bac66c
mkdir -p "$tool_root"
if [[ ! -x "$tool_root/bin/micromamba" ]]; then
  curl -L --fail --retry 2 https://micro.mamba.pm/api/micromamba/linux-64/latest \
    -o "$tool_root/micromamba.tar.bz2"
  tar -xjf "$tool_root/micromamba.tar.bz2" -C "$tool_root" bin/micromamba
fi
if [[ ! -x "$tool_root/llvm/bin/flang" ]]; then
  "$tool_root/bin/micromamba" create -y --no-rc -r "$tool_root/mamba" \
    -p "$tool_root/llvm" -f "$test_dir/toolchain-explicit.txt"
fi
if [[ ! -d "$tool_root/Enzyme/.git" ]]; then
  git clone https://github.com/EnzymeAD/Enzyme.git "$tool_root/Enzyme"
  git -C "$tool_root/Enzyme" checkout --detach "$enzyme_revision"
fi
actual_revision=$(git -C "$tool_root/Enzyme" rev-parse HEAD)
if [[ "$actual_revision" != "$enzyme_revision" ]]; then
  echo "Enzyme revision differs; use a fresh SAIGA_FORTRAN_TOOLS directory." >&2
  exit 1
fi
cmake -S "$tool_root/Enzyme/enzyme" -B "$tool_root/enzyme-build" -G Ninja \
  -DCMAKE_MAKE_PROGRAM="$tool_root/llvm/bin/ninja" \
  -DLLVM_DIR="$tool_root/llvm/lib/cmake/llvm" -DCMAKE_BUILD_TYPE=Release \
  -DENZYME_CLANG=OFF -DENZYME_FLANG=ON -DENZYME_FORTRAN=ON \
  -DENZYME_BC_LOADER=OFF -DCMAKE_EXPORT_PACKAGE_REGISTRY=OFF \
  -DCMAKE_Fortran_COMPILER="$tool_root/llvm/bin/flang"
cmake --build "$tool_root/enzyme-build" --target FlangEnzyme-21 EnzymeFortran -j12
