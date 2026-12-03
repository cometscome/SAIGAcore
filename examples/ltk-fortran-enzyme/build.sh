#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
ltk=${LTK_SOURCE:-/tmp/saiga-ltk-feasibility}
build_dir=${LTK_BUILD:-$example_dir/build}
shape=${LTK_SHAPE:-4,4,4,4}
driver=${LTK_TEST_DRIVER:-test_ltk}
case "$driver" in probe|test_ltk) ;; *) echo 'Unsupported test driver' >&2; exit 1;; esac
fc="$tool_root/llvm/bin/flang"
mkdir -p "$build_dir"
cd "$build_dir"
python3 "$example_dir/prepare_source.py" "$ltk" "$PWD/source" "$tool_root" "$shape"
ltk="$PWD/source"
flags=(-O1 -flto -I "$ltk/MODULE" -I . -I "$tool_root/enzyme-build/modules")
sources=(MODULE/g_module0.f LIBRARY/su3.f LIBRARY/rand.f LIBRARY/boundary_gauge.f GAUGE/meas1.f)
objects=()
for source in "${sources[@]}"; do
  object="$(basename "$source").bc"
  "$fc" "${flags[@]}" -c "$ltk/$source" -o "$object"
  objects+=("$object")
done
"$fc" "${flags[@]}" -c "$example_dir/bridge.f90" -o bridge.bc
"$fc" "${flags[@]}" -c "$example_dir/$driver.f90" -o driver.bc
"$tool_root/llvm/bin/llvm-link" "${objects[@]}" bridge.bc driver.bc -o linked.bc
"$tool_root/llvm/bin/llvm-dis" linked.bc -o linked.ll
ad_input=linked.bc
if [[ ${LTK_TYPE_HINTS:-1} == 1 ]]; then
  python3 "$example_dir/annotate_types.py" linked.ll typed.ll type-annotations.json
  ad_input=typed.ll
fi
"$tool_root/llvm/bin/opt" -load-pass-plugin="$tool_root/enzyme-build/Enzyme/FlangEnzyme-21.so" \
  -passes=enzyme "$ad_input" -o differentiated.bc
"$fc" -O2 -flto -fuse-ld="$tool_root/llvm/bin/ld.lld" differentiated.bc -o "$driver"
./"$driver"
