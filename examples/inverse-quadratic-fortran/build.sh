#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
build_dir=${INVERSE_QUADRATIC_BUILD:-$example_dir/build}
fc="$tool_root/llvm/bin/flang"
plugin="$tool_root/enzyme-build/Enzyme/FlangEnzyme-21.so"
mkdir -p "$build_dir"
cd "$build_dir"
"$fc" --version > compiler.txt
git -C "$tool_root/Enzyme" rev-parse HEAD > enzyme-commit.txt
# Enzyme is applied ONLY to the bilinear/operator unit. No solver is linked
# into its input IR, so CG iterations cannot be differentiated by this build.
"$fc" -O2 -I "$tool_root/enzyme-build/modules" -fpass-plugin="$plugin" \
  -c "$example_dir/bilinear_ad.f90" -o bilinear_ad.o
"$fc" -O2 -I . -I "$tool_root/enzyme-build/modules" \
  -c "$example_dir/test_inverse.f90" -o test_inverse.o
"$fc" bilinear_ad.o test_inverse.o -o test_inverse
./test_inverse
