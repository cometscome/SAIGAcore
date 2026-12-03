# CCS QCD inverse action: bounded Fortran / Enzyme / MPI profile

Status: experimental executable binding, CPU FP64, first-order reverse width 1.
This profile implements the laws in `050`, `060`, `070` for a specific complex
Fortran application. It does not extend the Julia face-only runtime or provide
a general Fortran SAIGA package. Commands and dated numerical evidence live in
[the example](../../examples/ccsqcd-enzyme/README.md).

## Mathematical map and source boundary

CCS QCD Solver Bench r248 applies an O(a)-improved Wilson operator and solves
the full-lattice equation using even/odd preconditioned BiCGStab. The benchmark
itself measures solves; this integration adds the fixed-source action

```text
D(U,kappa) = C(U,kappa,csw) - kappa M(U)
S(U,kappa;phi) = Re(phi^dagger (D^dagger D)^(-1) phi)
D^dagger eta = phi;  D chi = eta;  S = ||eta||^2
delta S = -2 Re(eta^dagger (delta D) chi)
```

The last line is the supplied first-order inverse-operation rule described in
[the inverse quadratic profile](inverse-quadratic-solve-v0.md). Enzyme generates
the derivatives of the original hopping, clover construction, packed-clover
multiplication and packing arithmetic. Native BiCGStab and its preconditioner
are outside AD; no iteration history is saved. The operator's clover dependence
on both U and kappa remains inside AD. Its numerical preconditioner is not an
extra determinant term in this full-lattice action.

Serial builds support fixed csw=0 and csw=1; this MPI slice fixes csw=1.
U and kappa may be jointly active or individually active with static activity.
Phi, csw, geometry and periodic boundary conditions remain fixed. Complex
gradients use `G=dS/dRe(U)+i*dS/dIm(U)` and `delta S=Re sum(conjg(G)*delta U)`.
All norms and inner products include owned components only.

For the benchmark normalization, `am0=1/(2*kappa)-4`, so
`dS/d(am0)=-2*kappa^2*dS/dkappa`. This states the dimensionless bare-mass
convention, not a renormalized physical-mass derivative. If the requested
operator is `Dphys=D/(2*kappa)`, fixed-phi `Sphys=4*kappa^2*S`; its derivative
also contains the derivative of this normalization. Do not silently drop it.

Two factor residuals and the combined normal-equation residual are recomputed
with the declared operator. Acceptance uses global relative 2-norms, default
threshold 5e-11, before writing caller gradients. This approximates the
mathematical inverse derivative; it is not AD of the stopping algorithm.
The synchronous driver owns saved vectors through reverse. Delayed reverse
with state mutation or arbitrary user pointers is outside this fixture's API.

## Ownership, wire map and valid regions

The global lattice is periodic in all four directions. Only spatial directions
are distributed, uniformly, with positive even local extents. The original
rank map is z-fast: `rank=(rx*Py+ry)*Pz+rz`, in `MPI_COMM_WORLD`.
Preparation collectively checks geometry equality, world size and even extents.
Other communicators, rank reordering, ragged domains, odd local extents and
boundary phases are unsupported, not inferred from matching shapes.

Canonical owned arrays use color, spin/color, t, z, y, x, direction order.
The wrapper converts these to the original even/odd half-time fields. Internal
arrays have halos; the public gradient has owned components only. A complex
number travels as adjacent real/imaginary doubles. Within a block color varies
fastest. No transfer conjugates or transposes numerical values.

Gauge exchange populates all ghost faces, edges and corners in the allocated
one-site halo. Spinor exchange populates faces only; other spinor ghosts remain
untouched and are not claimed valid. Each requested destination maps directly
to its global owner, including self-neighbors and repeated peers in small
periodic process grids. Thus these plans need no reverse relay-stage order.
An application using staged propagation must reverse its actual stage order;
this direct-owner implementation does not certify that different algorithm.

Preparation exchanges block source indices once. Forward packs owned blocks
into prepared buffers and overwrites destination ghosts with `MPI_Alltoallv`.
Reverse packs ghost cotangents, clears those overwritten destinations, reverses
the route and ADDS contributions to owners. Existing owned cotangents survive.
Independent labelled-coordinate and real-inner-product transpose checks cover
all mapped components and regions, separately from end-to-end action checks.

## Logical scalar and static activity

The objective is the SUM of owned local inverse-action contributions. Each
rank differentiates its local bilinear with the same logical scalar seed;
reverse halo exchange returns remote link contributions. Kappa is replicated:
each rank starts a fresh local kappa cotangent, sums only this new contribution,
then adds its completed caller baseline once. Reducing baseline plus delta
would multiply the baseline by the process count and is forbidden.

All ranks must select compatible activity and execution order. The Python
driver collectively rejects rank-varying activity before starting AD. Local
Enzyme uses static activity, including gauge-only and kappa-only entry points.
The binding supplies two explicit communication rules; it never makes active
communication inactive. This composition is not a generic differentiable
MPI_Allreduce rule or support for arbitrary rank-dependent control flow.

## Resource lifetime and memory

Each prepared plan owns a duplicated communicator, immutable block routes and
reused send/receive data buffers. Duplication isolates the native solver's
communication context but preserves its rank map. Calls are blocking and
nonreentrant. An augmented communication rule borrows a plan lease through
reverse. Collective close rejects outstanding leases, then frees buffers and
communicators; repeated close is harmless. Execute/acquire on closed plans
fails. All ranks must follow the same lifecycle; this is not fault recovery.

Use one route per contiguous component block, not duplicate route metadata for
every real component. Report persistent route/buffer bytes separately from
native solver workspaces, saved solve vectors, numerical shadows and AD tape.
No application allocation occurs in an exchange, but MPI internals can allocate.
Large fixed Fortran arrays still consume stack and Clover reverse still creates
many heap temporaries. Buffer reuse does not imply low total memory or scaling.

## Acceptance and limits

The fixture checks unchanged numerical source hashes, independent Wilson/clover
stencils and dense actions, global residuals, fresh-solve finite differences,
SU(3) tangent variation, partial activity, repeated nonunit seeds, nonzero
baselines, inaccurate-solve rejection, ghost transpose semantics and plan leases.
Decomposition comparisons check every owned gradient on the same global field,
not just a global scalar norm. Validation gathers global arrays for an oracle;
the actual operator, solver and reverse use only local fields and MPI traffic.

The tested 4x4x2x4 lattice uses grids 1x1x1, 2x1x1, 1x2x1 and 2x2x1 on one host.
The separate [timing report](../../examples/ccsqcd-enzyme/timing.md) measures
warm single-host strong scaling on this lattice and 8x8x4x8 with matched inputs,
solver accuracy and 1/2/4-core placement. It retains per-launch distributions
and checks every gradient component across decompositions before computing speedup.
No claim is made for multi-node performance, arbitrary global
sizes, z decomposition, temporal decomposition, GPUs, threaded/reentrant use,
csw gradients, active phi, HMC force normalization, log-determinants or higher
derivatives. A fixed-size validation binding is not a production solver API.
