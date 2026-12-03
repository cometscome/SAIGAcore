"""Warmed strong-scaling measurements; correctness work is outside timed blocks.

Every sample is max_rank(elapsed batch time)/batch size, with a barrier before
the batch. Timed cases use local fields only, include their real MPI traffic,
and never gather a global numerical field. Python driver overhead is included.
"""
import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import socket
import traceback
import numpy as np
import validate as v
from validate_mpi import MPIBackend


def digest(a):
    return hashlib.sha256(a.tobytes(order='F')).hexdigest()


def usage():
    r=resource.getrusage(resource.RUSAGE_SELF)
    return np.array([r.ru_utime,r.ru_stime,r.ru_minflt,r.ru_majflt,r.ru_nvcsw,r.ru_nivcsw],dtype=float)


def main(b,args):
    timer=ct.CDLL(str(args.timer.resolve()))
    timer.ccs_timing_now.restype=ct.c_double
    timer.ccs_timing_max.argtypes=[ct.c_double];timer.ccs_timing_max.restype=ct.c_double
    affinity=sorted(os.sched_getaffinity(0))
    assert len(affinity)==1, f'Expected one pinned CPU per rank, got {affinity}'
    cpus=np.empty(b.size,dtype=float);local_cpu=np.array([affinity[0]],dtype=float)
    b.lib.ccs_mpi_gather(b.ptr(local_cpu),b.ptr(cpus),1)
    assert len(set(cpus))==b.size,'Ranks share a CPU'
    shape=(b.nx*b.px,b.ny*b.py,b.nz*b.pz,b.nt)
    nx,ny,nz,nt=shape;us=(3,3,nt,nz,ny,nx,4);ss=(3,4,nt,nz,ny,nx)
    rng=np.random.default_rng(248)
    full_u=np.empty(us,dtype=complex,order='F')
    for idx in np.ndindex(us[2:]):
        a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));h=(a+a.conj().T)/2
        h-=np.trace(h)*np.eye(3)/3;ev,vec=np.linalg.eigh(h)
        full_u[(slice(None),slice(None))+idx]=(vec*np.exp(0.13j*ev))@vec.conj().T
    full_phi=v.farray(rng.normal(size=ss)+1j*rng.normal(size=ss))
    input_hash={'gauge':digest(full_u),'phi':digest(full_phi)}
    u,phi=b.local(full_u),b.local(full_phi);k=0.08;tol=1e-13
    expected=v.stencil(full_u,k,full_phi,1.0)
    stencil_error=float(np.max(abs(b.gather(b.apply(u,k,phi))-expected)))
    assert stencil_error<4e-13,stencil_error
    action,left,right,residuals,iterations=b.prepare(u,k,phi,tol)
    gu,gk=b.reverse(u,k,left,right)
    full_g=b.gather(gu)
    direction=v.farray(rng.normal(size=us)+1j*rng.normal(size=us))
    direction/=np.linalg.norm(direction);direction=b.local(direction)
    eps=1e-5
    fd=(b.prepare(v.farray(u+eps*direction),k,phi,tol)[0]-b.prepare(v.farray(u-eps*direction),k,phi,tol)[0])/(2*eps)
    gauge_error=abs(fd-b.inner(gu,direction).real)/(1+abs(fd))
    fd=(b.prepare(u,k+eps,phi,tol)[0]-b.prepare(u,k-eps,phi,tol)[0])/(2*eps)
    kappa_error=abs(fd-gk)/(1+abs(fd))
    assert max(gauge_error,kappa_error)<2e-6,(gauge_error,kappa_error)
    initial=[digest(a) for a in [u,phi,left,right]]
    # Canonical outputs and halo storage are prepared outside the timers.
    out=np.empty_like(phi,order='F');solution=np.empty_like(phi,order='F')
    kk=ct.c_double(k);tt=ct.c_double(tol);it=ct.c_int()
    gauge_halos=[np.zeros((18,nt//2+1,b.nz+2,b.ny+2,b.nx+2,4),order='F') for _ in range(2)]
    spinor_halos=[np.zeros((24,nt//2+1,b.nz+2,b.ny+2,b.nx+2,1),order='F') for _ in range(2)]
    operations={
        'apply_D':lambda:b.call('ccs_apply_d',u,kk,phi,out),
        'native_D_solve':lambda:b.call('ccs_solve',u,kk,phi,solution,tt,it),
        'prepare_action':lambda:b.prepare(u,k,phi,tol),
        'reverse_saved':lambda:b.reverse(u,k,left,right),
        'value_and_grad':lambda:b.value_and_grad(u,k,phi,tol=tol),
        'gauge_halo':lambda:b.call('ccs_halo_g',*gauge_halos),
        'spinor_halo':lambda:b.call('ccs_halo_s',*spinor_halos),
    }
    def sample(fn,repeats):
        timer.ccs_timing_barrier()
        start=timer.ccs_timing_now()
        for _ in range(repeats):fn()
        elapsed=timer.ccs_timing_now()-start
        return timer.ccs_timing_max(elapsed)/repeats
    for fn in operations.values():
        for _ in range(3):fn()
    batches={name:max(2,min(256,math.ceil(args.batch_seconds/sample(fn,2)))) for name,fn in operations.items()}
    samples={name:[] for name in operations}
    start_usage=usage();load_start=os.getloadavg()
    order_rng=np.random.default_rng(20261203)
    for _ in range(args.rounds):
        for name in order_rng.permutation(list(operations)):
            samples[name].append(sample(operations[name],batches[name]))
    delta=usage()-start_usage
    usage_all=np.empty((b.size,len(delta)),dtype=float)
    b.lib.ccs_mpi_gather(b.ptr(delta),b.ptr(usage_all),len(delta))
    # Ensure timing did not change the mathematical state or convergence.
    assert initial==[digest(a) for a in [u,phi,left,right]]
    raw_residual=b.norm(b.apply(u,k,solution)-phi)/b.norm(phi)
    assert raw_residual<5e-11,raw_residual
    final=b.value_and_grad(u,k,phi,tol=tol)
    assert abs(final[0]-action)<1e-10*(1+abs(action))
    assert b.norm(final[1]-gu)/(1+b.norm(gu))<3e-11
    assert abs(final[2]-gk)/(1+abs(gk))<3e-11
    assert final[4]==iterations
    report={
        'date':'2026-12-03','shape_xyzt':shape,'grid':[b.px,b.py,b.pz],
        'ranks':b.size,'cpus_by_rank':list(map(int,cpus)),
        'hostname':socket.gethostname(),'platform':platform.platform(),
        'python':platform.python_version(),'numpy':np.__version__,
        'environment':{name:os.environ.get(name) for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','MALLOC_ARENA_MAX','MALLOC_MMAP_THRESHOLD_','GLIBC_TUNABLES']},
        'load_average_start':load_start,'load_average_end':os.getloadavg(),
        'library_sha256':hashlib.sha256(args.library.read_bytes()).hexdigest(),
        'input_sha256':input_hash,'kappa':k,'csw':b.csw,'solve_tolerance':tol,
        'action':action,'kappa_gradient':gk,'iterations':iterations,'residuals':residuals,
        'native_D_iterations':it.value,'native_D_true_residual':raw_residual,
        'stencil_error':stencil_error,'gauge_fd_error':gauge_error,'kappa_fd_error':kappa_error,
        'rounds':args.rounds,'warm_calls_per_case':3,'requested_batch_seconds':args.batch_seconds,
        'sample_definition':'max_rank(batch MPI_Wtime elapsed)/repeats; pre-batch barrier; max reduction excluded',
        'scope':'warm single-host strong scaling; same fixed global inputs; compile, prepare plans, validation, gather and startup excluded; Python driver and operational MPI included',
        'solver_logging':'12 diagnostic WRITE statements omitted equally in timing builds; arithmetic/stopping unchanged',
        'usage_delta_by_rank':usage_all.tolist(),
        'usage_columns':['user_seconds','system_seconds','minor_faults','major_faults','voluntary_context_switches','involuntary_context_switches'],
        'cases':{},'status':'PASS',
    }
    for name,times in samples.items():
        report['cases'][name]={'batch_repeats':batches[name],'seconds_per_call':times,
            'median_seconds':float(np.median(times)),'min_seconds':min(times),'max_seconds':max(times),
            'p25_seconds':float(np.percentile(times,25)),'p75_seconds':float(np.percentile(times,75))}
    if b.rank==0:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(report,indent=2)+'\n')
        np.savez(args.output.with_suffix('.npz'),gradient=full_g,kappa=gk,action=action)
        print(json.dumps({'shape':shape,'grid':report['grid'],'iterations':iterations,
                          'median_ms':{name:d['median_seconds']*1e3 for name,d in report['cases'].items()}},indent=2),flush=True)
    b.lib.ccs_mpi_finish()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('library',type=Path);parser.add_argument('timer',type=Path);parser.add_argument('output',type=Path)
    parser.add_argument('--rounds',type=int,default=9);parser.add_argument('--batch-seconds',type=float,default=0.05)
    args=parser.parse_args()
    backend=MPIBackend(args.library)
    try:main(backend,args)
    except BaseException:
        traceback.print_exc();backend.lib.ccs_mpi_abort();raise
