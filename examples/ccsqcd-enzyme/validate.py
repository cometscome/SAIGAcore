"""Independent Wilson stencil, original BiCGStab, and Enzyme acceptance tests.

Only NumPy is required. All arrays crossing the explicit C ABI are contiguous
complex128 / float64; no Fortran descriptor is passed across languages.
"""
import ctypes as ct
import json
import os
from pathlib import Path
import sys
import numpy as np

NT, NZ, NY, NX = 4, 2, 2, 2
SS = (3, 4, NT, NZ, NY, NX)
US = (3, 3, NT, NZ, NY, NX, 4)
I4 = np.eye(4, dtype=complex)
pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]
GAMMA = [np.block([[np.zeros((2, 2)), -1j*p], [1j*p, np.zeros((2, 2))]]) for p in pauli]
GAMMA.append(np.diag([1, 1, -1, -1]))
G5 = np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]])


def farray(x):
    return np.array(x, dtype=np.complex128, order='F', copy=True)


def gamma5(x):
    return farray(np.einsum('ab,cbtzyx->catzyx', G5, x))


def clover_field(u):
    """Four oriented plaquettes at each site, with no checkerboard storage."""
    fields={}
    for mu in range(4):
        for nu in range(mu+1,4):
            q=np.zeros(u.shape[:-1],dtype=complex)
            a,b=mu+1,nu+1
            for path in [(a,b,-a,-b),(b,-a,-b,a),(-a,-b,a,b),(-b,a,b,-a)]:
                offset=[0]*4
                product=np.broadcast_to(np.eye(3)[:,:,None,None,None,None],q.shape).copy()
                for step in path:
                    direction=abs(step)-1
                    if step<0:
                        offset[direction]-=1
                    link=u[...,direction]
                    for d,delta in enumerate(offset):
                        link=np.roll(link,-delta,axis=[5,4,3,2][d])
                    if step<0:
                        link=link.swapaxes(0,1).conj()
                    product=np.einsum('abtzyx,bctzyx->actzyx',product,link)
                    if step>0:
                        offset[direction]+=1
                q+=product
            fields[mu,nu]=(q-q.swapaxes(0,1).conj())/(8j)
    return fields


def stencil(u, k, v, csw=0.0, fields=None):
    """Lexicographic periodic Wilson operator, independent of checkerboard code."""
    out = v.copy()
    for mu, axis in enumerate([5, 4, 3, 2]):
        link = u[..., mu]
        forward = np.roll(v, -1, axis=axis)
        backward = np.roll(v, 1, axis=axis)
        back_link = np.roll(link, 1, axis=axis)
        out -= k * np.einsum('abtzyx,ij,bjtzyx->aitzyx', link, I4-GAMMA[mu], forward)
        out -= k * np.einsum('batzyx,ij,bjtzyx->aitzyx', back_link.conj(), I4+GAMMA[mu], backward)
    if csw:
        fields=clover_field(u) if fields is None else fields
        for (mu,nu),field in fields.items():
            sigma=1j*GAMMA[mu]@GAMMA[nu]
            out-=k*csw*np.einsum('abtzyx,ij,bjtzyx->aitzyx',field,sigma,v)
    return farray(out)


class Backend:
    def __init__(self, path):
        self.lib = ct.CDLL(str(Path(path).resolve()))
        for name, count in [('ccs_apply_d', 4), ('ccs_solve', 6),
                            ('ccs_reverse_both', 7), ('ccs_reverse_u', 6), ('ccs_reverse_k', 6)]:
            fn = getattr(self.lib, name)
            fn.argtypes = [ct.c_void_p] * count
            fn.restype = None
        self.lib.ccs_setup()
        self.lib.ccs_variant.restype=ct.c_double
        self.csw=self.lib.ccs_variant()
        self.solves = 0

    @staticmethod
    def ptr(x):
        return x.ctypes.data_as(ct.c_void_p) if isinstance(x, np.ndarray) else ct.byref(x)

    def call(self, name, *args):
        getattr(self.lib, name)(*[self.ptr(a) for a in args])

    def norm(self,x):
        return np.linalg.norm(x)

    def inner(self,x,y):
        return np.vdot(x,y)

    def apply(self, u, k, x):
        y = np.empty(SS, dtype=complex, order='F')
        self.call('ccs_apply_d', u, ct.c_double(k), x, y)
        return y

    def solve(self, u, k, b, tol=1e-13, dagger=False):
        rhs = gamma5(b) if dagger else b
        x = np.empty(SS, dtype=complex, order='F')
        iterations = ct.c_int()
        self.call('ccs_solve', u, ct.c_double(k), rhs, x, ct.c_double(tol), iterations)
        self.solves += 1
        if dagger:
            x = gamma5(x)
        actual = gamma5(self.apply(u, k, gamma5(x))) if dagger else self.apply(u, k, x)
        residual = self.norm(actual-b)/self.norm(b)
        if not np.isfinite(residual) or residual > max(2e-11, 10*tol):
            raise RuntimeError(f'Unaccepted original solver residual {residual}')
        return x, residual, iterations.value

    def prepare(self, u, k, phi, tol=1e-13, acceptance=5e-11):
        eta, r1, it1 = self.solve(u, k, phi, tol, dagger=True)
        chi, r2, it2 = self.solve(u, k, eta, tol)
        dchi = self.apply(u, k, chi)
        r3 = self.norm(gamma5(self.apply(u, k, gamma5(dchi)))-phi)/self.norm(phi)
        if not np.isfinite([r1,r2,r3]).all() or max(r1,r2,r3) > acceptance:
            raise RuntimeError(f'Unaccepted true residuals {[r1,r2,r3]}, threshold {acceptance}')
        action = self.inner(eta, eta).real
        return action, dchi, chi, [r1, r2, r3], [it1, it2]

    def value_and_grad(self, u, k, phi, du=None, dk=0.0, seed=1.0,
                       tol=1e-13, acceptance=5e-11):
        # All solves and independent true residual checks precede accumulation.
        action,left,right,residuals,iterations=self.prepare(u,k,phi,tol,acceptance)
        du,dk=self.reverse(u,k,left,right,seed,du,dk)
        return action,du,dk,residuals,iterations

    def reverse(self, u, k, left, right, seed=1.0, du=None, dk=0.0, activity='both'):
        du = np.zeros(US, dtype=complex, order='F') if du is None else du
        dk = ct.c_double(dk)
        kk, ss = ct.c_double(k), ct.c_double(seed)
        before = self.solves
        if activity == 'both':
            self.call('ccs_reverse_both', u, du, kk, dk, left, right, ss)
        elif activity == 'u':
            self.call('ccs_reverse_u', u, du, kk, left, right, ss)
        elif activity == 'k':
            self.call('ccs_reverse_k', u, kk, dk, left, right, ss)
        else:
            raise ValueError(activity)
        assert self.solves == before
        return du, dk.value


def check(value, tolerance, name):
    if not np.isfinite(value) or value > tolerance:
        raise AssertionError(f'{name}: {value} > {tolerance}')
    print(f'{name}: {value:.6e}', flush=True)
    return float(value)


def main():
    backend = Backend(sys.argv[1])
    rng = np.random.default_rng(248)
    # Nontrivial SU(3) fields at every site, all directions and both parities.
    u = np.empty(US, dtype=complex, order='F')
    for idx in np.ndindex(US[2:]):
        a = rng.normal(size=(3, 3))+1j*rng.normal(size=(3, 3))
        h = (a+a.conj().T)/2
        h -= np.trace(h)*np.eye(3)/3
        ev, vec = np.linalg.eigh(h)
        u[(slice(None), slice(None))+idx] = (vec*np.exp(0.13j*ev))@vec.conj().T
    phi = farray(rng.normal(size=SS)+1j*rng.normal(size=SS))
    v = farray(rng.normal(size=SS)+1j*rng.normal(size=SS))
    w = farray(rng.normal(size=SS)+1j*rng.normal(size=SS))
    k = 0.08
    report = {'shape_xyzt': [NX, NY, NZ, NT], 'kappa': k, 'csw': backend.csw, 'seed': 248}
    fields=clover_field(u) if backend.csw else None
    report['stencil_error'] = check(np.max(abs(backend.apply(u,k,v)-stencil(u,k,v,backend.csw,fields))), 2e-13, 'independent stencil')
    lhs = np.vdot(w,backend.apply(u,k,v))
    rhs = np.vdot(gamma5(backend.apply(u,k,gamma5(w))),v)
    report['adjoint_error'] = check(abs(lhs-rhs)/(1+abs(lhs)), 2e-13, 'D adjoint identity')
    # Dense matrix uses only the independent stencil, not an original-code probe.
    n = phi.size
    dense = np.empty((n,n),dtype=complex)
    for j in range(n):
        e = np.zeros(SS,dtype=complex,order='F'); e.ravel(order='F')[j]=1
        dense[:,j]=stencil(u,k,e,backend.csw,fields).ravel(order='F')
    eta_ref = np.linalg.solve(dense.conj().T,phi.ravel(order='F'))
    action,left,right,residuals,iterations = backend.prepare(u,k,phi)
    report['action'] = float(action)
    report['residuals'] = residuals
    report['iterations'] = iterations
    check(abs(action-np.vdot(eta_ref,eta_ref).real)/(1+action), 2e-11, 'independent dense action')
    check(abs(action-np.vdot(phi,right).real)/(1+action), 2e-11, 'action orientations')
    saved=[a.copy() for a in (u,left,right)]
    gu,gk=backend.reverse(u,k,left,right)
    report['dS_dkappa']=gk
    report['dS_dam0']=-2*k*k*gk
    for original,old in zip((u,left,right),saved):
        assert np.array_equal(original,old), 'AD modified an input'
    only_u,_=backend.reverse(u,k,left,right,activity='u')
    _,only_k=backend.reverse(u,k,left,right,activity='k')
    check(np.max(abs(gu-only_u)),2e-11,'gauge-only activity')
    check(abs(gk-only_k),2e-10,'kappa-only activity')
    base=farray(rng.normal(size=US)+1j*rng.normal(size=US))
    accum=base.copy(order='F'); ak=0.23
    for _ in range(2):
        accum,ak=backend.reverse(u,k,left,right,seed=0.37,du=accum,dk=ak)
    check(np.max(abs(accum-base-0.74*gu)),2e-11,'repeated gauge accumulation')
    check(abs(ak-0.23-0.74*gk),2e-9,'repeated scalar accumulation')
    # Every real and imaginary gauge coordinate at the fixed-vector boundary.
    eps=1e-5
    maxerr=0.0
    for idx in np.ndindex(US):
        for phase,expected in [(1,gu[idx].real),(1j,gu[idx].imag)]:
            up=u.copy(order='F');um=u.copy(order='F')
            up[idx]+=eps*phase;um[idx]-=eps*phase
            bp=-2*np.vdot(left,backend.apply(up,k,right)).real
            bm=-2*np.vdot(left,backend.apply(um,k,right)).real
            fd=(bp-bm)/(2*eps)
            maxerr=max(maxerr,abs(fd-expected)/(1+abs(fd)))
    report['bilinear_all_coordinates_error']=check(maxerr,2e-6,'bilinear all real/imag coordinates')
    # Complete action: fresh original factor solves for every perturbation.
    direction=farray(rng.normal(size=US)+1j*rng.normal(size=US))
    direction/=np.linalg.norm(direction)
    ad=float(np.vdot(gu,direction).real)
    report['full_action_sweep']=[]
    for eps in [1e-3,1e-4,1e-5]:
        ap=backend.prepare(farray(u+eps*direction),k,phi)[0]
        am=backend.prepare(farray(u-eps*direction),k,phi)[0]
        fd=(ap-am)/(2*eps)
        e=check(abs(fd-ad)/(1+abs(fd)),2e-6,f'full action gauge h={eps}')
        ap=backend.prepare(u,k+eps,phi)[0]
        am=backend.prepare(u,k-eps,phi)[0]
        fd=(ap-am)/(2*eps)
        ek=abs(fd-gk)/(1+abs(fd))
        # Coarse step has visible truncation for kappa; require convergence below.
        report['full_action_sweep'].append({'h':eps,'gauge_error':e,'kappa_error':ek})
    check(report['full_action_sweep'][-1]['kappa_error'],2e-6,'full action kappa')
    # SU(3) tangent on a boundary link; matrix exponential from Hermitian eigensystem.
    loc=(0,0,0,0,0)
    h=np.array([[0.3,0.2j,0.1],[-0.2j,-0.2,0.05],[0.1,0.05,-0.1]])
    link=u[(slice(None),slice(None))+loc]
    delta=1j*h@link
    ad=np.vdot(gu[(slice(None),slice(None))+loc],delta).real
    ev,vec=np.linalg.eigh(h)
    eps=1e-5
    up=u.copy(order='F');um=u.copy(order='F')
    up[(slice(None),slice(None))+loc]=((vec*np.exp(1j*eps*ev))@vec.conj().T)@link
    um[(slice(None),slice(None))+loc]=((vec*np.exp(-1j*eps*ev))@vec.conj().T)@link
    fd=(backend.prepare(up,k,phi)[0]-backend.prepare(um,k,phi)[0])/(2*eps)
    report['su3_tangent_error']=check(abs(fd-ad)/(1+abs(fd)),2e-6,'SU3 boundary tangent')
    # Bare mass, with hopping-normalized D and fixed source.
    m0=1/(2*k)-4; eps=1e-4
    fd=(backend.prepare(u,1/(2*(m0+eps+4)),phi)[0]-backend.prepare(u,1/(2*(m0-eps+4)),phi)[0])/(2*eps)
    report['mass_error']=check(abs(fd-report['dS_dam0'])/(1+abs(fd)),2e-6,'bare mass chain rule')
    # Selected individual link coordinates at seams, both parities and all mu.
    errors=[]
    for mu in range(4):
        for parity in range(2):
            idx=(mu%3,(mu+1)%3,NT-1,NZ-1,NY-1,parity,mu)
            for phase,expected in [(1,gu[idx].real),(1j,gu[idx].imag)]:
                up=u.copy(order='F');um=u.copy(order='F')
                up[idx]+=1e-5*phase;um[idx]-=1e-5*phase
                fd=(backend.prepare(up,k,phi)[0]-backend.prepare(um,k,phi)[0])/2e-5
                errors.append(abs(fd-expected)/(1+abs(fd)))
    report['full_action_coordinate_error']=check(max(errors),2e-6,'full action boundary coordinates')
    # Actual premature solver stopping, not a mocked failure, must leave a baseline untouched.
    rejected=base.copy(order='F'); old=rejected.copy()
    try:
        backend.value_and_grad(u,k,phi,du=rejected,dk=0.23,tol=0.5)
    except RuntimeError:
        pass
    else:
        raise AssertionError('Loose solver unexpectedly accepted')
    assert np.array_equal(rejected,old)
    report['failed_solve_preserves_baseline']=True
    report['tolerance_sweep']=[]
    for tol in [1e-3,1e-7,1e-13]:
        _,l,r,res,its=backend.prepare(u,k,phi,tol,acceptance=0.1)
        gg,gkk=backend.reverse(u,k,l,r)
        report['tolerance_sweep'].append({'solver_tolerance':tol,'true_residuals':res,
            'iterations':its,'gauge_gradient_max_difference':float(np.max(abs(gg-gu))),
            'kappa_gradient_difference':abs(gkk-gk)})
    # The kappa value typical of the upstream benchmark is also exercised.
    k2=0.124
    s2,l2,r2,res2,its2=backend.prepare(u,k2,phi)
    g2,gk2=backend.reverse(u,k2,l2,r2)
    eps=1e-6
    fd=(backend.prepare(u,k2+eps,phi)[0]-backend.prepare(u,k2-eps,phi)[0])/(2*eps)
    report['near_critical']={'kappa':k2,'action':s2,'residuals':res2,'iterations':its2,
        'kappa_error':check(abs(fd-gk2)/(1+abs(fd)),2e-5,'kappa 0.124 derivative')}
    report['status']='PASS'
    print(json.dumps(report,indent=2),flush=True)
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
