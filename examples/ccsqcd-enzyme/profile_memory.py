"""Warm application/AD heap accounting; no claim to whole-process RSS or stack."""
import ctypes as ct
import json
from pathlib import Path
import sys
import time
import numpy as np
from validate import Backend,US,SS,farray

backend=Backend(sys.argv[1])
rng=np.random.default_rng(801)
u=np.zeros(US,dtype=complex,order='F')
for idx in np.ndindex(US[2:]):
    a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
    h=(a+a.conj().T)/2;h-=np.trace(h)*np.eye(3)/3
    ev,vec=np.linalg.eigh(h)
    u[(slice(None),slice(None))+idx]=(vec*np.exp(0.13j*ev))@vec.conj().T
phi=farray(rng.normal(size=SS)+1j*rng.normal(size=SS))
k=0.08
_,left,right,_,_=backend.prepare(u,k,phi)
gu=np.zeros_like(u,order='F')
out=np.empty(SS,dtype=complex,order='F')
kk,seed,dk=ct.c_double(k),ct.c_double(1),ct.c_double(0)
stats=np.zeros(7,dtype=np.int64)
backend.lib.ccs_memory_stats.argtypes=[ct.c_void_p]
names=['live_delta_bytes','peak_live_delta_bytes','total_requested_bytes',
       'total_usable_bytes','allocation_calls','free_calls','realloc_calls']
cases={
    'apply_D':lambda:backend.call('ccs_apply_d',u,kk,phi,out),
    'two_factor_solves_and_residuals':lambda:backend.prepare(u,k,phi),
    'reverse_gauge_and_kappa':lambda:backend.call('ccs_reverse_both',u,gu,kk,dk,left,right,seed),
    'reverse_gauge_only':lambda:backend.call('ccs_reverse_u',u,gu,kk,left,right,seed),
    'reverse_kappa_only':lambda:backend.call('ccs_reverse_k',u,kk,dk,left,right,seed),
}
report={'csw':backend.csw,'scope':'heap calls from application/AD objects only; excludes stack, Python and external runtimes',
        'owned_input_gauge_bytes':u.nbytes,'one_owned_spinor_bytes':phi.nbytes,
        'saved_left_right_bytes':left.nbytes+right.nbytes,'gauge_gradient_bytes':gu.nbytes,'cases':{}}
for name,operation in cases.items():
    operation()  # warm code and allocator; exclude compiler and first-call setup
    trials=[]
    for _ in range(5):
        backend.lib.ccs_memory_reset()
        start=time.perf_counter(); operation(); elapsed=time.perf_counter()-start
        backend.lib.ccs_memory_stats(stats.ctypes.data_as(ct.c_void_p))
        trial=dict(zip(names,map(int,stats)));trial['seconds']=elapsed
        assert trial['live_delta_bytes']==0, (name,trial)
        trials.append(trial)
    report['cases'][name]=trials
print(json.dumps(report,indent=2),flush=True)
Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+'\n')
