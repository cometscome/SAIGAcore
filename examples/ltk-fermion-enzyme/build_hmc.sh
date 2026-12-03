#!/usr/bin/env bash
set -euo pipefail
ulimit -s 65536
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
build_dir=${LTK_FERMION_BUILD:-$example_dir/build-hmc}
LTK_FERMION_BUILD="$build_dir" LTK_RUN_TESTS=0 bash "$example_dir/build.sh"
cd "$build_dir"
fc="$tool_root/llvm/bin/flang"
flags=(-O2 -fno-unroll-loops -I "$PWD/source/MODULE" -I . -I "$tool_root/enzyme-build/modules")
precision=${LTK_HMC_PRECISION:-fp64}
case "$precision" in original|fp64) ;; *) echo 'unsupported HMC precision' >&2; exit 1;; esac
if [[ "$precision" == fp64 ]]; then
 python3 "$example_dir/precision.py" source/LIBRARY/su3_hmc.f precision.json
fi
objects=()
for src in MODULE/hmc_module.f MODULE/debug1.f MODULE/aniso_module.f LIBRARY/su3_hmc.f HMCwithClover/staple.f HMCwithClover/hmc_clover.f HMCwithClover/hmc.f; do
 obj="$(basename "$src").o"
 "$fc" "${flags[@]}" -c "source/$src" -o "$obj"
 objects+=("$obj")
done
"$fc" "${flags[@]}" -c "$example_dir/hmc_runtime.f90" -o hmc_runtime.o
# Compile AD IR once to a native object to avoid repeating final LTO per driver.
"$fc" -O2 -fno-unroll-loops -flto -c differentiated.bc -o native.bc
"$tool_root/llvm/bin/llc" -O2 -filetype=obj -relocation-model=pic native.bc -o differentiated.o
for driver in hmc_ad hmc_original test_hmc test_operator test_clover hmc_benchmark; do
 "$fc" "${flags[@]}" -c "$example_dir/$driver.f90" -o "$driver.o"
 "$fc" "${flags[@]}" differentiated.o solver.o reference.o hmc_runtime.o "${objects[@]}" "$driver.o" -o "ltk_$driver"
done
./ltk_test_clover > clover-checks.txt
./ltk_test_operator > operator-checks.txt
./ltk_test_hmc > hmc-checks.txt
python3 "$example_dir/check_hmc.py" hmc-checks.txt "$precision" hmc-summary.json
./ltk_hmc_original > hmc-original.txt
./ltk_hmc_ad > hmc-ad.txt
cat clover-checks.txt
cat operator-checks.txt
cat hmc-checks.txt
cat hmc-original.txt
cat hmc-ad.txt
