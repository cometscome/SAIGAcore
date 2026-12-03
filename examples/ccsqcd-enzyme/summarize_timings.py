"""Check identical work/results before computing strong-scaling speedups."""
import argparse
import json
from pathlib import Path
import numpy as np

parser=argparse.ArgumentParser()
parser.add_argument('directory',type=Path)
args=parser.parse_args();root=args.directory
summary={}
for size in ['small','medium']:
    paths=sorted(root.glob(f'{size}-*-run*.json'))
    reports=[(p,json.loads(p.read_text())) for p in paths]
    assert reports, size
    baseline_path,baseline=next((p,d) for p,d in reports if d['ranks']==1)
    reference=np.load(baseline_path.with_suffix('.npz'))
    grids={};comparisons={}
    for path,data in reports:
        assert data['status']=='PASS'
        for key in ['input_sha256','shape_xyzt','kappa','csw','solve_tolerance','iterations','native_D_iterations','environment']:
            assert data[key]==baseline[key],(path,key)
        current=np.load(path.with_suffix('.npz'))
        errors={name:float(np.max(abs(current[name]-reference[name]))/(1+np.max(abs(reference[name]))))
                for name in ['gradient','kappa','action']}
        assert max(errors.values())<3e-11,(path,errors)
        comparisons[path.name]=errors
        grid='x'.join(map(str,data['grid']));grids.setdefault(grid,[]).append(data)
    assert set(grids)=={'1x1x1','2x1x1','1x2x1','2x2x1'},grids.keys()
    result={'shape_xyzt':baseline['shape_xyzt'],'iterations':baseline['iterations'],
            'decomposition_errors':comparisons,'grids':{}}
    for grid,runs in grids.items():
        assert len(runs)>=2,'Require at least two fresh MPI process launches per grid'
        result['grids'][grid]={'ranks':runs[0]['ranks'],'launches':len(runs),'cases':{}}
        for case in baseline['cases']:
            times=[t for d in runs for t in d['cases'][case]['seconds_per_call']]
            result['grids'][grid]['cases'][case]={
                'median_ms':float(np.median(times))*1000,'min_ms':min(times)*1000,'max_ms':max(times)*1000,
                'p25_ms':float(np.percentile(times,25))*1000,'p75_ms':float(np.percentile(times,75))*1000,
                'launch_medians_ms':[d['cases'][case]['median_seconds']*1000 for d in runs]}
    for grid,data in result['grids'].items():
        for case,measurement in data['cases'].items():
            baseline_ms=result['grids']['1x1x1']['cases'][case]['median_ms']
            measurement['speedup']=baseline_ms/measurement['median_ms']
            measurement['efficiency']=measurement['speedup']/data['ranks']
    summary[size]=result
summary['status']='PASS'
(root/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
for size in ['small','medium']:
    print(size,summary[size]['shape_xyzt'])
    print('grid, prepare_ms, reverse_ms, total_ms, total_speedup, total_efficiency')
    for grid in ['1x1x1','2x1x1','1x2x1','2x2x1']:
        d=summary[size]['grids'][grid]['cases'];total=d['value_and_grad']
        print(grid,*(round(d[c]['median_ms'],4) for c in ['prepare_action','reverse_saved','value_and_grad']),
              round(total['speedup'],3),round(total['efficiency'],3))
