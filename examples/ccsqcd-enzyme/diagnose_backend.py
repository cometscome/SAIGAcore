"""Reproduce bounded compiler barriers without changing the working build.

Run after build.sh and a default build_mpi.sh. Logs remain in ignored build/.
Success of a formerly failing case requires full numerical revalidation before
removing a workaround; this script does not equate compilation with correctness.
"""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess

resource.setrlimit(resource.RLIMIT_CORE,(0,0))
root=Path(__file__).resolve().parent
tools=Path(os.environ.get('SAIGA_FORTRAN_TOOLS','/tmp/saiga-fortran-tools'))
build=Path(os.environ.get('CCS_BUILD',str(root/'build'))).resolve()
source=build/'CCS_QCD_Solver_Bench-r248'
dest=build/'diagnostics';dest.mkdir(exist_ok=True)
opt=[str(tools/'llvm/bin/opt'),f'-load-pass-plugin={tools}/enzyme-build/Enzyme/FlangEnzyme-21.so']
report={}

def run(name,arguments):
    log=dest/f'{name}.txt'
    with log.open('w') as output:
        result=subprocess.run(arguments,stdout=output,stderr=subprocess.STDOUT,cwd=dest)
    lines=log.read_text(errors='replace').splitlines()
    errors=[line for line in lines if any(s in line.lower() for s in ['error:','phi node','no augmented forward'])]
    report[name]={'returncode':result.returncode,'diagnostic':errors[:4],
                  'status':'compiler failure reproduced' if result.returncode else 'compiled; numerical revalidation required'}

for variant in ['wilson','clover']:
    run(f'raw-{variant}',opt+['-passes=enzyme',str(source/f'{variant}.ll'),'-o',str(dest/f'raw-{variant}.bc')])

original=(root/'operator_ad.F90').read_text()
old='    f=0\n'+''.join(f'    f({i},:,:,:,:,:)=0.5d0\n' for i in [1,7,12,16,19,21])
new='    integer, parameter :: diag(6)=[1,7,12,16,19,21]\n    integer :: i\n    f=0\n    do i=1,6\n      f(diag(i),:,:,:,:,:)=0.5d0\n    end do\n'
assert original.count(old)==1
variant=dest/'index-table.F90';variant.write_text(original.replace(old,new))
subprocess.run([str(tools/'llvm/bin/flang'),'-O1','-flto','-fPIC','-I',str(source),'-I',str(root),
                '-I',str(tools/'enzyme-build/modules'),'-c',str(variant),'-o','index-table.bc'],cwd=dest,check=True)
subprocess.run([str(tools/'llvm/bin/llvm-dis'),'index-table.bc','-o','index-table.ll'],cwd=dest,check=True)
from annotate_types import annotate
typed,_=annotate((dest/'index-table.ll').read_text())
(dest/'index-table-typed.ll').write_text(typed)
run('constant-index-table',opt+['-passes=enzyme','index-table-typed.ll','-o','index-table-ad.bc'])
mpi=build/'mpi-2-1-1/CCS_QCD_Solver_Bench-r248/mpi-linked.bc'
run('mpi-without-registration-pass',opt+['-passes=enzyme',str(mpi),'-o','unregistered-mpi.bc'])
report['operator_wrapper_sha256']=hashlib.sha256(original.encode()).hexdigest()
(dest/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
