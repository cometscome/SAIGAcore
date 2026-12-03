"""Independent native-primal, finite-difference and JVP/VJP checks."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import ctypes as C
import json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
lib=C.CDLL(str(ROOT/'build/libsaiga_complex_linalg.so'))
P=C.c_void_p;I=C.c_int
for name,ints,ptrs in [('zmatmul',3,3),('zqr',2,3),('zsvd',2,4),('zmatmul_jvp',3,5),
                       ('zqr_q_jvp',2,4),('zsvd_jvp',2,7),('zmatmul_vjp',3,5),
                       ('zqr_q_vjp',2,4),('zsvd_vjp',2,7)]:
    f=getattr(lib,'saiga_'+name+'_checked');f.argtypes=[I]*ints+[P]*ptrs;f.restype=I
lib.saiga_linalg_last_error.restype=C.c_char_p
rng=np.random.default_rng(1401)
def random(m,n):return np.asfortranarray(rng.normal(size=(m,n))+1j*rng.normal(size=(m,n)))
def zeros(m,n):return np.zeros((m,n),complex,order='F')
def p(x):assert x.flags.f_contiguous;return x.ctypes.data_as(P)
def call(name,dimensions,*arrays,reject=False):
    code=getattr(lib,'saiga_'+name+'_checked')(*dimensions,*map(p,arrays))
    if reject:assert code!=0,name;return lib.saiga_linalg_last_error().decode()
    if code:raise AssertionError((name,lib.saiga_linalg_last_error().decode()))
def close(a,b,tol=2e-8):
    err=float(np.linalg.norm(np.asarray(a)-b)/max(1.,np.linalg.norm(a),np.linalg.norm(b)))
    assert np.isfinite(err) and err<tol,(err,tol);return err
def inner(a,b):return float(np.vdot(a,b).real)
def qr(a):
    m,n=a.shape;q=zeros(m,n);r=zeros(n,n);call('zqr',(m,n),a,q,r);return q,r
def svd(a):
    m,n=a.shape;r=min(m,n);u=zeros(m,r);s=np.zeros(r);v=zeros(r,n);call('zsvd',(m,n),a,u,s,v);return u,s,v
def invariant(a,w,k):
    u,s,v=svd(a);return inner(w,(u[:,:k]*s[:k])@v[:k])
def coordinate_fd(a,loss,g):
    maxerr=0.;h=2e-6
    for j in range(a.shape[1]):
      for i in range(a.shape[0]):
       for phase in (1.,1j):
        plus=a.copy(order='F');minus=a.copy(order='F');plus[i,j]+=h*phase;minus[i,j]-=h*phase
        fd=(loss(plus)-loss(minus))/(2*h)
        maxerr=max(maxerr,close(fd,g[i,j].real if phase==1. else g[i,j].imag))
    return maxerr
def test_product():
    reports=[]
    for m,n,k in ((2,4,3),(4,2,1),(1,1,3)):
        a,b=random(m,k),random(k,n);da,db=random(m,k),random(k,n);g=random(m,n)
        c,dc=zeros(m,n),zeros(m,n);ga,gb=zeros(m,k),zeros(k,n)
        call('zmatmul',(m,n,k),a,b,c);close(c,a@b,1e-13)
        call('zmatmul_jvp',(m,n,k),a,da,b,db,dc)
        call('zmatmul_vjp',(m,n,k),a,b,g,ga,gb)
        dual=close(inner(g,dc),inner(ga,da)+inner(gb,db),1e-12)
        err=max(coordinate_fd(a,lambda x:inner(g,x@b),ga),coordinate_fd(b,lambda x:inner(g,a@x),gb))
        reports.append(dict(shape=[m,n,k],duality=dual,coordinate_fd=err))
    return reports
def test_qr():
    reports=[]
    for m,n in ((5,3),(3,3),(4,1)):
        a,da,g=random(m,n),random(m,n),random(m,n);q,r=qr(a);close(q@r,a,1e-13)
        dq,ga=zeros(m,n),zeros(m,n)
        call('zqr_q_jvp',(m,n),q,r,da,dq);call('zqr_q_vjp',(m,n),q,r,g,ga)
        dual=close(inner(g,dq),inner(ga,da),1e-12)
        err=coordinate_fd(a,lambda x:inner(g,qr(x)[0]),ga)
        h=2e-6;close(dq,(qr(a+h*da)[0]-qr(a-h*da)[0])/(2*h))
        call('zqr_q_jvp',(m,n),q,r,zeros(m,n),dq);close(dq,zeros(m,n),1e-14)
        reports.append(dict(shape=[m,n],duality=dual,coordinate_fd=err))
    return reports
def test_svd():
    reports=[]
    for m,n in ((4,7),(7,4),(3,3),(3,1),(1,3)):
        a,da,w=random(m,n),random(m,n),random(m,n);u,s,v=svd(a);r=min(m,n);k=max(1,r-1)
        close((u*s)@v,a,1e-13);close(s,np.linalg.svd(a,compute_uv=False),1e-13)
        du,dv=zeros(m,r),zeros(r,n);ds=np.zeros(r)
        call('zsvd_jvp',(m,n),u,s,v,da,du,ds,dv)
        close((du*s)@v+(u*ds)@v+(u*s)@dv,da,1e-12)
        gu,gv=zeros(m,r),zeros(r,n);gs=np.zeros(r)
        gu[:,:k]=(w@v[:k].conj().T)*s[:k];gv[:k]=s[:k,None]*(u[:,:k].conj().T@w)
        gs[:k]=np.real(np.diag(u[:,:k].conj().T@w@v[:k].conj().T))
        ga=zeros(m,n);call('zsvd_vjp',(m,n),u,s,v,gu,gs,gv,ga)
        dual=close(inner(gu,du)+inner(gs,ds)+inner(gv,dv),inner(ga,da),1e-12)
        err=coordinate_fd(a,lambda x:invariant(x,w,k),ga)
        call('zsvd_jvp',(m,n),u,s,v,np.asfortranarray(1j*a),du,ds,dv)
        phase=close((du*s)@v+(u*ds)@v+(u*s)@dv,1j*a,1e-12)
        reports.append(dict(shape=[m,n],duality=dual,coordinate_fd=err,phase=phase))
    return reports
def test_rejections():
    reports=[];a=random(4,3);q,r=qr(a);u,s,v=svd(a);dq=np.full((4,3),9+2j,order='F');before=dq.copy()
    badr=r.copy(order='F');badr[-1,-1]=0
    reports.append(call('zqr_q_jvp',(4,3),q,badr,a,dq,reject=True));assert np.array_equal(dq,before)
    badr=r.copy(order='F');badr[0,0]+=1j
    reports.append(call('zqr_q_jvp',(4,3),q,badr,a,dq,reject=True));assert np.array_equal(dq,before)
    du=zeros(4,3);ds=np.zeros(3);dv=zeros(3,3);bad=s.copy();bad[1]=bad[0]
    reports.append(call('zsvd_jvp',(4,3),u,bad,v,a,du,ds,dv,reject=True));assert not du.any()
    bad=s.copy();bad[-1]=0;reports.append(call('zsvd_jvp',(4,3),u,bad,v,a,du,ds,dv,reject=True))
    gu=np.asfortranarray(1j*u);reports.append(call('zsvd_vjp',(4,3),u,s,v,gu,np.zeros(3),zeros(3,3),dq,reject=True));assert np.array_equal(dq,before)
    reports.append(call('zqr_q_jvp',(4,3),q,r,a,q,reject=True))
    nan=a.copy(order='F');nan[0,0]=np.nan;reports.append(call('zqr_q_jvp',(4,3),q,r,nan,dq,reject=True));assert np.array_equal(dq,before)
    reports.append(call('zqr',(2,3),a,q,r,reject=True))
    return reports
def main():
    result={'status':'running'};path=ROOT/'results/numerical.json';path.write_text(json.dumps(result))
    result.update(product=test_product(),qr=test_qr(),svd=test_svd(),rejections=test_rejections(),status='passed')
    path.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
