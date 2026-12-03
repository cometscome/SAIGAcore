"""Paired outputs and warmed total-process timings (four HMC trajectories)."""
import json,resource,statistics,subprocess,sys,time,os
from pathlib import Path
build=Path(sys.argv[1]).resolve();dest=Path(sys.argv[2]);n=7
resource.setrlimit(resource.RLIMIT_STACK,(64*1024*1024,resource.getrlimit(resource.RLIMIT_STACK)[1]))
def run(mode):
 start=time.perf_counter()
 p=subprocess.run([str(build/('ltk_hmc_'+mode))],check=True,capture_output=True,text=True)
 return time.perf_counter()-start,p.stdout
outputs={};times={x:[] for x in ['original','ad']}
for mode in times:_,outputs[mode]=run(mode)
for trial in range(n):
 for mode in (['original','ad'] if trial%2==0 else ['ad','original']):
  seconds,_=run(mode);times[mode].append(seconds)
rows={k:[line.split() for line in v.splitlines() if line.startswith('HMC ')] for k,v in outputs.items()}
assert len(rows['original'])==len(rows['ad'])==4
errors=[0.]*6
for a,b in zip(rows['original'],rows['ad']):
 assert a[2]==b[2] and a[-1]==b[-1]
 for i,(x,y) in enumerate(zip(a[3:9],b[3:9])):
  error=abs(float(x)-float(y));assert error<1e-8,(i,error)
  errors[i]=max(errors[i],error)
report={'allocator_environment':{k:os.environ.get(k) for k in ['MALLOC_TRIM_THRESHOLD_','MALLOC_MMAP_THRESHOLD_']},'trials':n,'trajectories_per_process':4,'includes':'startup, setup, refresh, MD, energy, Metropolis, output','clock':'perf_counter wall seconds; alternating order; one warmup per mode','times_seconds':times,'median_seconds':{k:statistics.median(v) for k,v in times.items()},'range_seconds':{k:[min(v),max(v)] for k,v in times.items()},'max_abs_paired_difference':dict(zip(['H0','H1','delta_H','accept_probability','random','plaquette'],errors)),'accepted':[x[-1] for x in rows['ad']]}
report['AD_over_original']=report['median_seconds']['ad']/report['median_seconds']['original']
dest.write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
