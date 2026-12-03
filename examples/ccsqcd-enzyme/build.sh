#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
build_dir=${CCS_BUILD:-$example_dir/build}
fc="$tool_root/llvm/bin/flang"
opt="$tool_root/llvm/bin/opt"
plugin="$tool_root/enzyme-build/Enzyme/FlangEnzyme-21.so"
export OPENBLAS_NUM_THREADS=1
python3 "$example_dir/prepare_source.py" "$build_dir"
cd "$build_dir/CCS_QCD_Solver_Bench-r248"
"$fc" --version > ../compiler.txt
git -C "$tool_root/Enzyme" rev-parse HEAD > ../enzyme-commit.txt
if ! grep -q 'flang version 21.1.8' ../compiler.txt || \
   [[ $(cat ../enzyme-commit.txt) != 6d31bfedec0202322bb29e7f3130817680bac66c ]]; then
  echo 'Unaudited compiler/backend: revalidate the raw lowering and type bridge first.' >&2
  exit 1
fi
# Primal release, including the original even/odd-preconditioned BiCGStab.
"$fc" -O2 -fPIC -D_REVISION_='"r248"' -c \
  comlib.F90 lattice_class.F90 ccs_qcd_solver_bench_class.F90 ccs_qcd_solver_bench.F90
"$fc" comlib.o lattice_class.o ccs_qcd_solver_bench_class.o ccs_qcd_solver_bench.o -o original_bench
./original_bench 1 0.08d0 0.d0 1.d-13 > original-wilson.txt 2>&1
./original_bench 1 0.08d0 1.d0 1.d-13 > original-clover.txt 2>&1
for variant in wilson clover; do
  defines=()
  if [[ $variant == clover ]]; then defines=(-DCCS_CLOVER); fi
  "$fc" -O1 -flto -fPIC "${defines[@]}" -I . -I "$example_dir" \
    -I "$tool_root/enzyme-build/modules" -c "$example_dir/operator_ad.F90" -o "$variant.bc"
  "$tool_root/llvm/bin/llvm-dis" "$variant.bc" -o "$variant.ll"
  python3 "$example_dir/annotate_types.py" "$variant.ll" "$variant-typed.ll" "$variant-types.json"
  # No solver object, initialization, I/O or random generator is in this AD input.
  "$opt" -load-pass-plugin="$plugin" -passes=enzyme "$variant-typed.ll" \
    -o "$variant-differentiated.bc" > "$variant-ad.log" 2>&1
  "$fc" -O2 -fPIC -flto -c "$variant-differentiated.bc" -o "$variant-ad.o"
  "$fc" -O2 -fPIC "${defines[@]}" -I . -I "$example_dir" \
    -I "$tool_root/enzyme-build/modules" -c "$example_dir/solver_bridge.F90" -o "$variant-solver.o"
  "$fc" -shared -fPIC -flto -fuse-ld="$tool_root/llvm/bin/ld.lld" \
    "$variant-ad.o" "$variant-solver.o" comlib.o lattice_class.o ccs_qcd_solver_bench_class.o \
    -o "libccs_$variant.so"
  python3 "$example_dir/validate.py" "./libccs_$variant.so" "../$variant-validation.json" \
    > "$variant-validation.log" 2>&1
  python3 -c 'import json,sys; r=json.load(open(sys.argv[1])); print(sys.argv[1],r["status"],"action",r["action"])' \
    "../$variant-validation.json"
done
python3 "$example_dir/test_type_bridge.py" wilson.ll clover.ll
