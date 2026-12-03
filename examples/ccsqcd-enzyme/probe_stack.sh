#!/usr/bin/env bash
# Separate O2 object evidence. Not the exact final Flang LTO binary or peak RSS.
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
build_dir=${CCS_BUILD:-$example_dir/build}
cd "$build_dir/CCS_QCD_Solver_Bench-r248"
for variant in wilson clover; do
  "$tool_root/llvm/bin/opt" '-passes=default<O2>' "$variant-differentiated.bc" -o "$variant-stack.bc"
  "$tool_root/llvm/bin/llc" -O2 -relocation-model=pic -stack-size-section -filetype=obj \
    "$variant-stack.bc" -o "$variant-stack.o"
  "$tool_root/llvm/bin/llvm-readobj" --stack-sizes "$variant-stack.o" > "$variant-stack.txt"
done
