#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
ltk=${LTK_SOURCE:-/tmp/saiga-ltk-feasibility}
build_dir=${LTK_FERMION_BUILD:-$example_dir/build}
shape=${LTK_SHAPE:-2,2,2,2}
fc="$tool_root/llvm/bin/flang"
mkdir -p "$build_dir"
cd "$build_dir"
python3 "$example_dir/prepare.py" "$ltk" "$PWD/source" "$shape"
flags=(-O1 -flto -I "$PWD/source/MODULE" -I . -I "$tool_root/enzyme-build/modules")
sources=(MODULE/g_module0.f MODULE/fpara_module.f MODULE/f_module.f MODULE/f_bound.f LIBRARY/su3.f LIBRARY/rand.f LIBRARY/boundary_gauge.f LIBRARY/boundary_fermi.f FERMIONwithClover/operator.f FERMIONwithClover/clover.f FERMIONwithClover/clover_bound.f FERMIONwithClover/wilson_bound.f GAUGE/meas1.f)
objects=()
for src in "${sources[@]}"; do
 obj="$(basename "$src").bc"
 "$fc" "${flags[@]}" -c "source/$src" -o "$obj"
 objects+=("$obj")
done
"$fc" "${flags[@]}" -c "$example_dir/bridge.f90" -o bridge.bc

"$tool_root/llvm/bin/llvm-link" "${objects[@]}" bridge.bc -o linked.bc
cp linked.bc optimized.bc
"$tool_root/llvm/bin/llvm-dis" optimized.bc -o optimized.ll
python3 "$example_dir/annotate_types.py" optimized.ll typed.ll type-annotations.json
python3 "$example_dir/check_metadata.py" "$PWD"
"$tool_root/llvm/bin/opt" -load-pass-plugin="$tool_root/enzyme-build/Enzyme/FlangEnzyme-21.so" -passes=enzyme typed.ll -o differentiated.bc
"$fc" -O2 -fno-unroll-loops -I "$PWD/source/MODULE" -I . -I "$tool_root/enzyme-build/modules" -c source/FERMIONwithClover/solver.f -o solver.o
"$fc" -O2 -fno-unroll-loops -I "$PWD/source/MODULE" -I . -I "$tool_root/enzyme-build/modules" -c "$example_dir/reference.f90" -o reference.o
if [[ ${LTK_RUN_TESTS:-1} == 1 ]]; then
 "$fc" -O2 -fno-unroll-loops -I "$PWD/source/MODULE" -I . -I "$tool_root/enzyme-build/modules" -c "$example_dir/test_fermion.f90" -o test.o
 "$fc" -O2 -fno-unroll-loops -flto -fuse-ld="$tool_root/llvm/bin/ld.lld" differentiated.bc solver.o reference.o test.o -o test_fermion
 ./test_fermion
fi
