# Physical map checked before the fermion/HMC integration

Source: LTK commit `d1cb032f7851f73f0e9a750ed5c6d258f5d621f0`.
The CMake-selected solver is `FERMIONwithClover/CGwithClover.f`, not the
similarly named `cg.f`. The initial audit selected Wilson fermions; the current extension includes clover with active Csw, chemical
potential zero, r=1 and hopping parameter 0.08. Beta is 1.9 for HMC; hidden anisotropy gamma_G is explicitly set to 1.

| Code | Mathematical role |
|---|---|
| `wxvect(y,x,2)` | y=W(U)x |
| `wxvect(y,x,3)` | y=W(U)^dagger x |
| `cg0(eta,phi,2)` | W^dagger eta=phi |
| `cg0(xi,eta,1)` | W xi=eta, hence xi=(W^dagger W)^(-1) phi |
| HMC `action` fermion term `eta*eta` | S_f=phi^dagger(W^dagger W)^(-1)phi |
| HMC `mdinit`: phi=W^dagger eta_noise | Pseudofermion refresh; phi must subsequently remain fixed during the MD trajectory and its force/finite-difference evaluations |
| `fshift` | Forward U(x) and backward U(x-mu)^dagger transport with (r-gamma_mu)/(r+gamma_mu) |
| `set_wing_f1` | Signed face copies, spatial periodic and temporal antiperiodic BC |
| `set_wing_g2` | Periodic gauge halo copies including corners |
| `stepp` / `steppf` | Original analytic gauge / fermion momentum kicks, used only as HMC comparison after independent AD/FD checks |
| `stepu` | U <- exp(i dt p_a lambda_a/2) U |
| `hmc_mod` momentum norm | K=1/2 sum_(links,a) p_a^2 |

The independent Wilson reference constructs gamma matrices from Pauli matrices,
uses modulo-owned indices and explicit temporal boundary signs, and never
calls LTK shifts/halos. Dense inverse-action validation uses pivoted elimination
of that reference W^dagger. It is a small-lattice oracle, not the production
solver. Original W/W^dagger, their adjoint law and the scalar action are checked
before accepting derivatives. Original LTK numerical files remain untouched.

## AD and solver boundary

The differentiated scalar is B=-2 Re(eta^dagger W(U) xi), with eta/xi fixed in
this call. It produces the derivative of S_f at the solved configuration but
its value is not S_f. Solves use zero initial guesses and eps=1e-26, a squared
absolute residual threshold in LTK. The bridge recomputes relative residuals
for both factor equations and the combined normal equation, requiring <1e-12.
The solver body is compiled as a native object outside the input to Enzyme.

The raw Fortran path fails because active COMMON lacks a shadow; supplying
that shadow exposes an unsupported allocatable-runtime derivative. The working
binding lifts the gauge COMMON into fshift's explicit argument, makes the
operator scratch explicit/local, uses fixed-size function results, and selects the
original Wilson part, then adds the clover binding described below. Its arithmetic bodies are extracted from pinned LTK;
source and staged hashes are recorded. It is a representation adaptation,
not a claim that unchanged LTK lowering differentiates natively. No Dirac
derivative or application analytic force is supplied to Enzyme.

## Force convention and conservation

For G=dS/dRe(U)+i dS/dIm(U), define M=U G^dagger. With Hermitian generators
T_a=lambda_a/2, delta U=i T_a U delta q_a gives

```text
dS/dq_a = -Im Tr(T_a M)
c_a = algblink(TAH(M))_a = 2 Im Tr(T_a M)
delta p_a = (dt/2) c_a
```

Both original and AD paths use LTK's `projlink`, `algblink` and `stepu`.
`LTK_HMC_PRECISION=original` preserves their original kind choices. The default
`fp64` mode applies `precision.py` identically to both paths: CMPLX becomes
DCMPLX, gprojct's implicit REAL determinant becomes REAL*8, and pi is a REAL*8
constant. Upstream files remain untouched; staged hashes record the correction.
Raw code showed ~5e-5 reversal error; shared FP64 brought it near roundoff on 2^4.
Their finite precision remains part of the comparison; projection
of a sum can differ from separately projected terms by roundoff. The gauge
energy S_g=6 beta V (1-plaq) differs from the original HMC gauge energy only
by a constant, so Hamiltonian differences and forces agree.

The conserved continuum-MD quantity is H=K+S_g+S_f. Test a fixed trajectory
length at several step sizes, forward/reverse trajectories, and paired HMC
acceptance runs. It is incorrect to require the action alone to be constant.
Short paired runs do not establish equilibrium ensemble correctness or long
production-run stability.

## Timing fairness and limits

Use the same compiler, operator parameters, boundary conditions, source,
starting configuration, zero solve guesses and residual criteria. Time warmed
force calls separately for gauge, fermion and both, and time a complete MD
trajectory. Report median and range; build/JIT time is excluded. The AD binding
copies gauge/spinor workspaces and can allocate reverse tape. No allocation-free,
low-memory, MPI, GPU, preconditioning or higher-derivative claim follows.


The derivative entry receives active gauge and spinor scratch arguments with
zeroed caller-owned shadows. This avoids Enzyme aggregate-zero stores that LLVM
SROA expanded into >300,000 instructions at 4^4. These workspaces remain active;
they are not marked constant. The private wrapper owns their lifetime, and
original inputs/saved vectors are unchanged. It is a bounded compiler/workspace
remedy, not a change to the inverse derivative or a low-memory implementation.


Allocator policy is part of timing provenance. Default glibc heap trimming made
standalone analytic-force chains incur many more page faults/system time than
AD chains, while a benchmark that warms both paths has a different heap history.
Repeat with MALLOC_TRIM_THRESHOLD_=-1 and MALLOC_MMAP_THRESHOLD_=16777216 applied
to both processes, and retain both results. This changes allocation policy, not
numerical formulas. Do not attribute such system-time differences to AD arithmetic.

## Clover and active Csw source audit

`FERMIONwithClover/clover.f:MKFmunu` sums the four oriented plaquettes Q
in each mu<nu plane, then stores F=(i/8) hop Csw (Q-Q^dagger).
`vclover` multiplies this matrix by sigma_mu_nu=(i/2)[gamma_mu,gamma_nu].
Thus D=D_W+Csw C(U) is affine in Csw with fixed hop. The independent reference
constructs gamma commutators and the four closed paths using modulo coordinates;
it does not call LTK shifts or MKFmunu. Both D and D^dagger are checked.

The native operator uses COMMON /clover/. Refresh this matrix before source
generation, each solve and each perturbed action. At the AD boundary lift the
cache and all workspaces to arguments, and rebuild F from active U/Csw inside
the differentiated function. Freezing F would omit requested derivatives.
For S=phi^dagger(D^dagger D)^(-1)phi, chi=(D^dagger D)^(-1)phi and eta=D chi,
partial S/partial Csw=-2 Re(eta^dagger C(U)chi). Enzyme generates this derivative
from original clover arithmetic; a separate insertion D(U,1)-D(U,0) checks it.
U and phi stay fixed for this partial derivative, and every finite-difference
action runs fresh native solves. The saved vectors are fixed only inside the
first-order derivative functional.

Legacy thresholds are inconsistent: wxvect enables clover for abs(Csw)>0.001,
whereas steppf enables its force for abs(Csw)>1e-5. The staged source removes
both gates, defining the smooth operator family even at zero. This is an
explicit semantic repair near zero, distinct from representation-only changes.
At the reported HMC Csw=1 both legacy branches are already enabled.

The bound MKFmunu uses explicit integer ivec2 fields to avoid an opaque Flang
constructor initializer. Its unreachable munu>6 STOP is removed only because
the nested mu<nu loops have exactly six iterations. Original cimaglink aliases
x and y; one in-place dummy makes this intended mutation explicit. These are
bounded source adaptations, not general support for arbitrary aliasing or
Fortran runtime initialization. No handwritten clover derivative is supplied.
