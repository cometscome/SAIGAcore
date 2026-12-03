# Communication Adjoint Contract

Status: implemented baseline v0.1

## Scope and prerequisites

These are laws for the stated mathematical maps, not a requirement that all
backends share a storage type. Numeric conformance is tested within tolerances;
it is not a machine-checked proof. Current execution is blocking real-valued
CPU MPI, width-one periodic faces, reverse width 1. The complex copy/add law
below is an adapter contract; this generic distribution does not include a
complex MPI field adapter. Complex phase transforms, corner halos, tensor
redistribution and arbitrary aliasing remain unvalidated by that generic runtime.

All participating ranks call compatible operations in the same order. Plans
remain open through reverse and metadata stays fixed. Primal and shadow
numerical storage allocations are distinct; fixed metadata may be borrowed.
Communication buffers are mutually disjoint and do
not alias fields. Different faces may read the same owned component (e.g. a
1x1 local lattice). Adapters provide correct pack/copy/add
implementations. Runtime checks catch selected metadata errors, not every
possible violation of these prerequisites or arbitrary rank-local failures.

An AD-generated shadow need not retain the primal's scalar metadata values.
For such types, the optional `communication_shadow` adapter hook combines fixed
primal metadata with mutable shadow storage before reverse communication.
The returned object must alias that storage, leave unrelated cotangents alone,
and never redirect numerical writes into primal data. The current transfer
contract differentiates packed mutable values, not topology or phase metadata.

## Cartesian component packing contract (C-PACK)

This section is a Cartesian profile contract, not a required Tensor interface.
`owned_shape(adapter, field)` returns the two positive owned lattice extents.
`component_shape(adapter, field)` returns `()` for a scalar, or positive
component extents such as `(nrow, ncol)` for a matrix at every site.
The component shape agrees across ranks and stays fixed for a prepared plan.

A face excludes corner ghosts. Its sites are ordered by increasing coordinate
along the other lattice axis. Within each site, the first component index
varies fastest, then the second, etc. For a matrix and face site `t`, using
one-based indices, the wire position is

```text
k = a + nrow * ((b - 1) + ncol * (t - 1))
buffer_length = prod(component_shape) * number_of_face_sites
```

Each component is copied without transpose, permutation, conjugation, or
numerical transformation. Physical storage ordering is application-owned and
may differ between ranks. All pack/unpack and shadow methods use this same
logical wire order; reverse unpack ADDS to the matching owned component.
Shadow construction preserves the logical layout and shape of the primal.

The component's owner is identified in the prepared runtime communicator, not
implicitly in `MPI.COMM_WORLD`. A binding must align its application's rank and
coordinate conventions with this profile. The compatibility obligation and
current gaps in detecting same-shape topology changes are specified in
[070](070-application-integration.md). A face-only completion also does not
certify application corner halos or a whole-field cache as valid.

For the current implementation, communication buffers are CPU `Vector{Float64}`.
This is a backend restriction, not a general SAIGA law. Prepare checks component
shape and adjacent face compatibility collectively before posting requests;
execution rejects changed local shapes/component metadata collectively. A
matching count alone does not establish matching component meaning. That is
an adapter obligation, checked by labelled-component tests as well as adjoints.

### Complex copy/add profile (C-COMPLEX-COPY)

An adapter may represent each complex entry by two real wire components.
For matrix-valued sites one possible component shape is `(2,nrow,ncol)`:
real part then imaginary part, followed by row, column and face site in
C-PACK order. Define and test that mapping before claiming adapter support.
Only communication buffers need conversion, not whole fields.

For real objectives the cotangent convention is
`bar_z = dS/d(real(z)) + i*dS/d(imag(z))`, so
`dS = real(sum(conj(bar_z) * dz))` with the sum taken componentwise.
The transfer is an unweighted complex copy/add, equivalently two independent
real transfers. Its adjoint adds the same complex cotangent to the owner and
clears or retains the ghost according to the destination update. No conjugation
is inserted into this pure routing map. Local adjoints/conjugations in the
application are differentiated by Enzyme, not by the storage adapter.

A conforming adapter needs labelled tests of both wire components, the real
inner-product adjoint law, and composed finite differences of both real and
imaginary coordinates. These are required checks, not an implemented generic
complex MPI test. Complex-valued final outputs, alternate Wirtinger conventions
and phase-weighted transfers need separately specified contracts.

## Requirements and executable evidence

Paths below are relative to `examples/distributed-primitives-enzyme/test/`.
Test names/IDs are stable obligations; a path is not itself a success claim.
The example README records dated runs, versions and limits.

| ID | Guarantee | Evidence | Not established by this test |
|---|---|---|---|
| C-PACK | Specified site/component arrives at specified ghost | `matrix_components_mpi_case.jl`: labelled routing, pack order, mixed layouts | Arbitrary adapters, complex transformations |
| C-OVERWRITE | Copy in forward; owner add and ghost clear in reverse | `transfer_semantics_mpi_case.jl`, `cartesian_2d_mpi_case.jl`, matrix case | Unsupported alias patterns |
| C-ACCUMULATE | Add in forward; owner add and ghost retain in reverse | Same three cases, repeated epochs and inner-product tests | Async/overlapping epochs |
| C-SUM | All arriving rank-local cotangents are summed | `mpi_case.jl`: nested rank-weighted allreduce | Other collective operations |
| C-SEED | One logical final objective seed, independent of primitive rule | `mpi_case.jl`, `cartesian_2d_mpi_case.jl` (nonzero seed rank) | All output ownership modes |
| C-BASELINE | Existing replicated gradient counted once | `mpi_case.jl`: prefilled replicated shadow | Arbitrary replicated custom structures |
| C-COMPOSE | Local AD and communication compose for tested ordinary functions | Scalar and matrix Cartesian cases: independent reference/finite difference | All functions, all activity/alias configurations |
| C-METADATA | Reject incompatible shape/component metadata before point-to-point traffic | Scalar and matrix Cartesian cases | Recovery from MPI/device/adapter execution failures |
| C-SHADOW-METADATA | Reverse communication borrows fixed primal metadata and updates shadow storage only | `mixed_field_mpi_case.jl` | Active metadata, arbitrary mixed structures or aliases |

Adjoint consistency alone is insufficient: two incorrect maps can be adjoints
of each other. Therefore C-PACK uses labelled values and independently specified
destinations, while C-OVERWRITE/C-ACCUMULATE test transpose laws and C-COMPOSE
compares with a reference that uses neither MPI routes nor adapter packing.
Resource obligations and tests are in `060-resource-lifecycle.md`.

## Halo exchange

A halo route and its destination update are separate parts of the contract.
Let `x` be owned values, `g` the pre-transfer ghost values, and `H` the halo
route. SAIGA v0.1 implements both of the following maps.

### Overwrite destination

```text
forward: (x, g) -> (x, Hx)
reverse: dx_before = dx_after + H' dg_after
         dg_before = 0
```

The old ghost contents do not affect the output, so their cotangent is zero.
After adding the communicated contribution to its owner, reverse consumes and
clears the ghost shadow.

### Accumulate destination

```text
forward: (x, g) -> (x, g + Hx)
reverse: dx_before = dx_after + H' dg_after
         dg_before = dg_after
```

The input ghost participates through the identity map, so reverse must retain
its cotangent. The communication contribution is still added to the owner, but
the ghost shadow is not cleared.

The update is selected independently of the route:

```julia
overwrite = SAIGA.PeriodicHalo1D() # default
accumulate = SAIGA.PeriodicHalo1D(
    update=SAIGA.AccumulateDestination(),
)
```

In both cases the route transpose sums every ghost cotangent back into the
corresponding owned shadow.

```text
forward: owner value  --copy--> ghost value
reverse: owner shadow <--add--- ghost shadow
```

The reverse is an accumulation, not a copy, because one owned value may have
multiple consumers.

For a periodic one-dimensional decomposition:

```text
d_owned[previous_rank(r)].last += d_left_halo[r]
d_owned[next_rank(r)].first    += d_right_halo[r]
```

The implementation must execute communication epochs in the reverse of their
primal dependency order. The conformance test applies one accumulate plan
twice; its reverse therefore applies the transposed route twice while retaining
the original ghost dependence. Message tags, streams, and device
synchronization are implementation details, but their behavior must preserve
this mathematical mapping.

## Reduction semantics

A replicated all-reduce result has one rank-local use on every rank. Therefore
the transpose of `AllreduceSum` sums all cotangents that arrive at those uses:

```text
forward: y[r]  = sum_s x[s]
reverse: dx[r] = sum_s dy[s]
```

This primitive rule is independent of whether the value is the final objective
or an intermediate value. In particular, a primitive pullback must not select
only one root cotangent; doing so discards valid rank-local uses of an
intermediate all-reduce result.

A kernel boundary must separately declare whether:

- one global objective is replicated on every rank; or
- independent rank-local objectives are subsequently summed.

The initial halo-stencil reference declares `SingleReplicated(seed_rank=0)`.
The collective AD driver uses Enzyme split reverse and passes the unit return
seed on that rank and zero on every other rank. A real-MPI implementation must
avoid multiplying that seed by the number of ranks merely because the reduced
scalar is replicated.

The conformance suite includes a composition in which an all-reduce result is
weighted differently on each rank and then reduced again. Its derivative
requires the first all-reduce pullback to collect every rank's contribution.

## Fixed tensor redistribution (proposed obligations)

A tensor redistribution is specified by a logical source/destination index map,
source and destination ownership in the actual communicator, local storage
positions, wire ordering and destination update semantics. A metadata-only lazy
permutation and a physical data redistribution are distinct operations; neither
shape equality nor an adjoint identity establishes the intended map.

For a complete bijective route `P` with overwrite destination:

```
forward: (x,y) -> (x,Px)
reverse: dx_before = dx_after + P^T dy_after
         dy_before = 0
```

For packed Alltoallv, transpose the **actual packed map**: gather destination
cotangents in the recorded receive order, exchange with forward receive
counts/displacements as reverse send counts/displacements, then add through the
inverse packing positions at source owners. Sending values back to the right
rank with the wrong within-message order is incorrect. Integer position messages
are fixed metadata; their associated floating-point payload remains active.
Zero peer counts are valid independently of whether a rank has numerical storage.

An accumulate update would retain `dy_before=dy_after`; a many-to-one route
would sum incoming contributions. Those are mathematical obligations, not
implemented variants of the bijective-overwrite example. Never apply inverse
permutation logic to a nonbijective map without establishing its transpose.
Validate MPI count/displacement bounds and destination coverage before numerical
traffic. Keep route buffers/metadata valid through reverse.

The [distributed tensor profile](profiles/distributed-tensor-contraction-v0.md)
requires labelled routes, transpose identities and complete-contraction finite
differences. This mathematical contract does not add a tensor Alltoallv operation
to the Julia runtime or certify empty-rank, weighted-route or arbitrary
redistribution implementations.


## Replicated factor outputs

For an operation with partitioned matrix inputs but replicated numerical outputs
(such as singular values), a downstream use on every rank contributes a separate
cotangent. Sum those contributions before applying the factorization pullback.
Do not all-reduce the existing baselines of partitioned matrix gradients. This is
independent of the driver's choice of one logical final scalar seed.

The optional [MPI complex companion](../implementations/mpi-complex-linalg/README.md)
implements this distinction for its specific block-cyclic factorization boundary
and exercises rank-dependent singular-value uses and intermediate Allreduce
outputs. It does not change the existing Julia runtime's supported field types.
