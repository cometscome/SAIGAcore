"""Actual MPI composition and independent route, adjoint and serial-oracle tests.

Global arrays below belong only to the validation oracle. Operator, BiCGStab
and Enzyme execution use rank-local fields and prepared halo exchanges.
"""
import ctypes as ct
import json
from pathlib import Path
import sys
import traceback
import numpy as np
import validate as v


class MPIBackend(v.Backend):
    def __init__(self,path):
        super().__init__(path)
        info=np.zeros(9,dtype=np.int32)
        self.lib.ccs_mpi_info(info.ctypes.data_as(ct.c_void_p))
        self.nx,self.ny,self.nz,self.nt,self.px,self.py,self.pz,self.rank,self.size=map(int,info)
        self.rx=self.rank//(self.py*self.pz);self.ry=(self.rank//self.pz)%self.py;self.rz=self.rank%self.pz
        v.NX,v.NY,v.NZ,v.NT=self.nx,self.ny,self.nz,self.nt
        v.SS=(3,4,self.nt,self.nz,self.ny,self.nx)
        v.US=(3,3,self.nt,self.nz,self.ny,self.nx,4)
        self.lib.ccs_mpi_sum.argtypes=[ct.c_void_p,ct.c_int]
        self.lib.ccs_mpi_gather.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_int]
        self.lib.ccs_halo_acquire.argtypes=[ct.c_int];self.lib.ccs_halo_acquire.restype=ct.c_void_p
        self.lib.ccs_halo_transpose.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p]
        self.lib.ccs_halo_reverse.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p]
        self.lib.ccs_mpi_activity.argtypes=[ct.c_int];self.lib.ccs_mpi_activity.restype=ct.c_int

    def sum(self,value):
        data=np.array([value],dtype=np.float64)
        self.lib.ccs_mpi_sum(data.ctypes.data_as(ct.c_void_p),1)
        return float(data[0])

    def norm(self,x):
        return np.sqrt(self.sum(np.vdot(x,x).real))

    def inner(self,x,y):
        z=np.vdot(x,y)
        return self.sum(z.real)+1j*self.sum(z.imag)

    def reverse(self,u,k,left,right,seed=1.0,du=None,dk=0.0,activity='both'):
        mode={'both':0,'u':1,'k':2}[activity]
        if self.lib.ccs_mpi_activity(mode):
            raise ValueError('Rank-varying input activity rejected before AD')
        # kappa is replicated. Sum only the new local cotangent, then add the
        # completed caller baseline once. Gauge baselines are owned/distributed.
        gu,delta=super().reverse(u,k,left,right,seed,du,0.0,activity)
        return gu,dk+self.sum(delta)

    def local(self,a):
        return v.farray(a[:,:,:,self.rz*self.nz:(self.rz+1)*self.nz,
                         self.ry*self.ny:(self.ry+1)*self.ny,self.rx*self.nx:(self.rx+1)*self.nx,...])

    def gather(self,a):
        buffers=np.empty(a.shape+(self.size,),dtype=complex,order='F')
        self.lib.ccs_mpi_gather(self.ptr(a),self.ptr(buffers),2*a.size)
        shape=list(a.shape);shape[3]*=self.pz;shape[4]*=self.py;shape[5]*=self.px
        full=np.empty(shape,dtype=complex,order='F')
        for rank in range(self.size):
            rx=rank//(self.py*self.pz);ry=(rank//self.pz)%self.py;rz=rank%self.pz
            full[:,:,:,rz*self.nz:(rz+1)*self.nz,ry*self.ny:(ry+1)*self.ny,rx*self.nx:(rx+1)*self.nx,...]=buffers[...,rank]
        return full


def route_tests(b):
    errors={}
    for kind in [0,1]:
        nc,nd=(18,4) if kind==0 else (24,1)
        shape=(nc,b.nt//2+1,b.nz+2,b.ny+2,b.nx+2,nd)
        fields=[np.full(shape,-777.0,order='F') for _ in range(2)]
        expected=[a.copy(order='F') for a in fields]
        masks=[np.zeros(shape,dtype=bool,order='F') for _ in range(2)]
        for p in range(2):
            for tb,z,y,x,mu in np.ndindex(shape[1:]):
                t=2*tb+((x+y+z+p)%2)
                outside=sum([x in (0,b.nx+1),y in (0,b.ny+1),z in (0,b.nz+1),t in (0,b.nt+1)])
                gx=(b.rx*b.nx+x-1)%(b.nx*b.px);gy=(b.ry*b.ny+y-1)%(b.ny*b.py)
                gz=(b.rz*b.nz+z-1)%(b.nz*b.pz);gt=(t-1)%b.nt
                label=1e7*mu+1e5*np.arange(nc)+1e3*gx+1e2*gy+10*gz+gt
                idx=(slice(None),tb,z,y,x,mu)
                if outside==0:
                    fields[p][idx]=label;expected[p][idx]=label
                elif kind==0 or outside==1:
                    expected[p][idx]=label;masks[p][idx]=True
        name='ccs_halo_g' if kind==0 else 'ccs_halo_s'
        b.call(name,*fields)
        error=b.sum(sum(np.max(abs(a-e)) for a,e in zip(fields,expected)))
        v.check(error,0.0,f'halo labelled map kind={kind}')
        rng=np.random.default_rng(901+b.rank+kind*100)
        x=[np.array(rng.normal(size=shape),order='F') for _ in range(2)]
        y=[np.array(rng.normal(size=shape),order='F') for _ in range(2)]
        hx=[a.copy(order='F') for a in x];hty=[a.copy(order='F') for a in y]
        b.call(name,*hx)
        b.lib.ccs_halo_transpose(kind,*[b.ptr(a) for a in hty])
        lhs=b.sum(sum(np.vdot(a,c).real for a,c in zip(hx,y)))
        rhs=b.sum(sum(np.vdot(a,c).real for a,c in zip(x,hty)))
        adj=v.check(abs(lhs-rhs)/(1+abs(lhs)),2e-12,f'halo adjoint kind={kind}')
        for a,mask in zip(hty,masks):
            assert np.all(a[mask]==0), 'overwritten ghost cotangent not consumed'
        # A live custom-rule tape prevents closure; release through real reverse.
        lease=b.lib.ccs_halo_acquire(kind)
        assert b.lib.ccs_mpi_close()==1
        zeros=[np.zeros(shape,order='F') for _ in range(2)]
        b.lib.ccs_halo_reverse(kind,*[b.ptr(a) for a in zeros],lease)
        errors[str(kind)]={'map_error':error,'adjoint_error':adj}
    return errors


def main(b):
    report={'grid':[b.px,b.py,b.pz],'global_shape':[4,4,2,4],'csw':1.0,'routes':route_tests(b)}
    rng=np.random.default_rng(248)
    us=(3,3,4,2,4,4,4);ss=(3,4,4,2,4,4)
    full_u=np.empty(us,dtype=complex,order='F')
    for idx in np.ndindex(us[2:]):
        a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));h=(a+a.conj().T)/2
        h-=np.trace(h)*np.eye(3)/3;ev,vec=np.linalg.eigh(h)
        full_u[(slice(None),slice(None))+idx]=(vec*np.exp(0.13j*ev))@vec.conj().T
    full_phi=v.farray(rng.normal(size=ss)+1j*rng.normal(size=ss))
    full_v=v.farray(rng.normal(size=ss)+1j*rng.normal(size=ss))
    u,phi,x=map(b.local,[full_u,full_phi,full_v]);k=0.08
    applied=b.gather(b.apply(u,k,x))
    reference=v.stencil(full_u,k,full_v,1.0)
    report['stencil_error']=v.check(np.max(abs(applied-reference)),3e-13,'MPI independent stencil')
    action,left,right,residuals,iterations=b.prepare(u,k,phi)
    gu,gk=b.reverse(u,k,left,right)
    full_g=b.gather(gu)
    report.update(action=action,dS_dkappa=gk,dS_dam0=-2*k*k*gk,residuals=residuals,iterations=iterations)
    # Independent serial dense solve: only rank 0 uses the oracle; no part of
    # the distributed primal or reverse calls this routine or gathers fields.
    if b.rank==0:
        fields=v.clover_field(full_u);n=full_phi.size
        dense=np.empty((n,n),dtype=complex)
        for j in range(n):
            e=np.zeros(ss,dtype=complex,order='F');e.ravel(order='F')[j]=1
            dense[:,j]=v.stencil(full_u,k,e,1.0,fields).ravel(order='F')
        eta=np.linalg.solve(dense.conj().T,full_phi.ravel(order='F'))
        report['dense_action_error']=v.check(abs(action-np.vdot(eta,eta).real)/(1+action),3e-11,'MPI dense reference')
    # Partial activity, existing baselines and a nonunit logical output seed.
    only_u,_=b.reverse(u,k,left,right,activity='u');_,only_k=b.reverse(u,k,left,right,activity='k')
    v.check(b.sum(np.max(abs(gu-only_u))),2e-10,'MPI gauge-only')
    v.check(abs(gk-only_k),2e-9,'MPI kappa-only')
    baseline=np.full(v.US,0.1+0.2j,order='F');acc=baseline.copy(order='F');ak=0.23
    for _ in range(2):acc,ak=b.reverse(u,k,left,right,0.37,acc,ak)
    report['baseline_error']=v.check(b.sum(np.max(abs(acc-baseline-0.74*gu))),2e-10,'MPI owned baseline')
    report['replicated_baseline_error']=v.check(abs(ak-0.23-0.74*gk),2e-8,'MPI replicated baseline once')
    if b.size>1:
        try:b.reverse(u,k,left,right,activity='u' if b.rank==0 else 'both')
        except ValueError:pass
        else:raise AssertionError('Rank-varying activity accepted')
    direction=v.farray(rng.normal(size=us)+1j*rng.normal(size=us));direction/=np.linalg.norm(direction)
    local_dir=b.local(direction);ad=b.inner(gu,local_dir).real
    report['finite_differences']=[]
    for eps in [1e-4,1e-5]:
        ap=b.prepare(v.farray(u+eps*local_dir),k,phi)[0];am=b.prepare(v.farray(u-eps*local_dir),k,phi)[0]
        fd=(ap-am)/(2*eps);eu=v.check(abs(fd-ad)/(1+abs(fd)),3e-6,'MPI full action gauge')
        ap=b.prepare(u,k+eps,phi)[0];am=b.prepare(u,k-eps,phi)[0]
        fd=(ap-am)/(2*eps);ek=abs(fd-gk)/(1+abs(fd))
        report['finite_differences'].append({'h':eps,'gauge_error':eu,'kappa_error':ek})
    v.check(ek,3e-6,'MPI full action kappa')
    # A gauge tangent crosses a process boundary in the multi-axis case.
    loc=(0,0,1,1,0);h=np.array([[.3,.2j,.1],[-.2j,-.2,.05],[.1,.05,-.1]])
    link=full_u[(slice(None),slice(None))+loc];ev,vec=np.linalg.eigh(h);eps=1e-5
    up=full_u.copy(order='F');um=full_u.copy(order='F')
    up[(slice(None),slice(None))+loc]=((vec*np.exp(1j*eps*ev))@vec.conj().T)@link
    um[(slice(None),slice(None))+loc]=((vec*np.exp(-1j*eps*ev))@vec.conj().T)@link
    fd=(b.prepare(b.local(up),k,phi)[0]-b.prepare(b.local(um),k,phi)[0])/(2*eps)
    ad=np.vdot(full_g[(slice(None),slice(None))+loc],1j*h@link).real
    report['tangent_error']=v.check(abs(fd-ad)/(1+abs(fd)),3e-6,'MPI SU3 tangent')
    rejected=baseline.copy(order='F')
    try:b.value_and_grad(u,k,phi,du=rejected,tol=0.5)
    except RuntimeError:pass
    else:raise AssertionError('Inaccurate solve accepted')
    assert np.array_equal(rejected,baseline)
    memory=np.zeros(2,dtype=np.uint64);b.lib.ccs_mpi_memory(memory.ctypes.data_as(ct.c_void_p))
    report['prepared_communication_bytes_per_rank']=list(map(int,memory))
    assert b.lib.ccs_mpi_close()==0
    assert b.lib.ccs_mpi_close()==0
    assert b.lib.ccs_halo_ready(0)==0
    report['status']='PASS'
    if b.rank==0:
        dest=Path(sys.argv[2]);dest.write_text(json.dumps(report,indent=2)+'\n')
        np.savez(dest.with_suffix('.npz'),gradient=full_g,kappa=gk,action=action)
        print(json.dumps(report,indent=2),flush=True)
    b.lib.ccs_mpi_finish()


if __name__=='__main__':
    backend=MPIBackend(sys.argv[1])
    try:main(backend)
    except BaseException:
        traceback.print_exc();backend.lib.ccs_mpi_abort();raise
