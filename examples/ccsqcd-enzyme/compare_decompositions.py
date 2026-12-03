"""Compare the same global objective and every owned gradient component."""
import json
from pathlib import Path
import sys
import numpy as np

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'build'
baseline=np.load(root/'mpi-1-1-1/validation.npz')
report={}
for grid in ['2-1-1','1-2-1','2-2-1']:
    candidate=np.load(root/f'mpi-{grid}/validation.npz')
    errors={name:float(np.max(abs(candidate[name]-baseline[name]))/(1+np.max(abs(baseline[name]))))
            for name in ['action','kappa','gradient']}
    assert max(errors.values())<3e-11,(grid,errors)
    report[grid]=errors
report['status']='PASS'
(root/'mpi-decomposition-comparison.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
