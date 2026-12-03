#!/usr/bin/env bash
set -euo pipefail
example_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tool_root=${SAIGA_FORTRAN_TOOLS:-/tmp/saiga-fortran-tools}
grid=${CCS_GRID:-2,1,1}
shape=${CCS_SHAPE:-4,4,2,4}
build_dir=${CCS_MPI_BUILD:-$example_dir/build/mpi-${grid//,/-}}
fc="$tool_root/llvm/bin/flang"
mpi_prefix=$(mpicc --showme:incdirs | awk '{print $1}')
read -ra mpi_link <<< "$(mpifort --showme:link)"
source_options=()
if [[ ${CCS_QUIET_SOLVER:-0} == 1 ]]; then source_options+=(--quiet-solver); fi
python3 "$example_dir/prepare_source.py" "$build_dir" --shape "$shape" --grid "$grid" --mpi "${source_options[@]}"
cd "$build_dir/CCS_QCD_Solver_Bench-r248"
"$fc" --version > ../compiler.txt
git -C "$tool_root/Enzyme" rev-parse HEAD > ../enzyme-commit.txt
mpiexec --version > ../mpi-version.txt
mpifort --showme > ../mpi-toolchain.txt
if ! grep -q 'flang version 21.1.8' ../compiler.txt || \
   [[ $(cat ../enzyme-commit.txt) != 6d31bfedec0202322bb29e7f3130817680bac66c ]]; then
  echo 'Unaudited compiler/backend: revalidate the lowering and custom-rule ABI.' >&2
  exit 1
fi
python3 - "$mpi_prefix/mpif.h" <<'PY'
import sys,hashlib,json
from pathlib import Path
p=Path(sys.argv[1]);original=p.read_text()
lines=original.splitlines(keepends=True)
kept=[s for s in lines if "include 'mpif-sizeof.h'" not in s.lower()]
assert len(lines)-len(kept)==1
Path('mpif.h').write_text(''.join(kept))
Path('../mpi-header.json').write_text(json.dumps({'source':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),
    'change':'omit unused gfortran-generated MPI_SIZEOF generic, incompatible with Flang kinds'},indent=2)+'\n')
PY
"$fc" -O2 -fPIC -I . -I "$mpi_prefix" -c comlib.F90 lattice_class.F90 ccs_qcd_solver_bench_class.F90
"$fc" -O1 -flto -fPIC -DCCS_CLOVER -DCCS_MPI -I . -I "$example_dir" \
  -I "$tool_root/enzyme-build/modules" -c "$example_dir/operator_ad.F90" -o mpi.bc
"$tool_root/llvm/bin/llvm-dis" mpi.bc -o mpi.ll
heap_bytes=$(python3 -c 'import sys; px,py,pz=map(int,sys.argv[1].split(","));nx,ny,nz,nt=map(int,sys.argv[2].split(","));print(16*9*(nt//2+1)*(nz//pz+2)*(ny//py+2)*(nx//px+2)*4)' "$grid" "$shape")
python3 "$example_dir/annotate_types.py" mpi.ll mpi-typed.ll mpi-types.json --mpi --heap-bytes "$heap_bytes"
python3 "$example_dir/test_type_bridge.py" mpi.ll --mpi --heap-bytes "$heap_bytes"
"$tool_root/llvm/bin/clang" -O1 -fPIC -emit-llvm -c "$example_dir/mpi_rules.c" -o mpi-rules.bc
"$tool_root/llvm/bin/llvm-link" mpi-typed.ll mpi-rules.bc -o mpi-linked.bc
"$tool_root/llvm/bin/opt" -load-pass-plugin="$tool_root/enzyme-build/Enzyme/FlangEnzyme-21.so" \
  -passes=preserve-nvvm,enzyme,preserve-nvvm-end mpi-linked.bc -o mpi-differentiated.bc > mpi-ad.log 2>&1
"$fc" -O2 -fPIC -flto -c mpi-differentiated.bc -o mpi-ad.o
"$fc" -O2 -fPIC -DCCS_CLOVER -DCCS_MPI -I . -I "$example_dir" \
  -I "$tool_root/enzyme-build/modules" -c "$example_dir/solver_bridge.F90" -o mpi-solver.o
mpicc -O2 -fPIC -Wall -Wextra -c "$example_dir/mpi_runtime.c" -o mpi-runtime.o
"$fc" -shared -fPIC -flto -fuse-ld="$tool_root/llvm/bin/ld.lld" \
  mpi-ad.o mpi-solver.o mpi-runtime.o comlib.o lattice_class.o ccs_qcd_solver_bench_class.o \
  "${mpi_link[@]}" -o libccs_mpi.so
echo "$PWD/libccs_mpi.so"
