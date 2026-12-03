# Implementation architecture

SAIGA separates application-owned numerical calculations from distributed AD
semantics. Contracts are language-neutral; the current executable binding is
Julia with Enzyme and MPI. Read the [specification index](../spec/000-overview.md)
for guarantees, prerequisites, evidence and missing enforcement.

## Layers

1. The application owns its types, local formulas and storage. Ordinary functions
   call injected capabilities at communication points.
2. A field adapter supplies storage allocation, numerical shadow initialization,
   packing and transpose packing. It contains no application mathematical pullback.
3. SAIGA Core describes activity-independent ownership, argument roles, mutation,
   logical outputs, prepared operations and their lifetimes.
4. The MPI extension executes the specified transfer map. The Enzyme/MPI
   extension delegates reverse to the same communication adjoint primitives.
5. Optional local backend companions supply rules for unsupported binary
   numerical calls. The complex BLAS companion is independent of MPI and Core.

The Julia package is in `implementations/julia`. Loading MPI activates
`SAIGAMPIExt`; loading Enzyme and MPI activates `SAIGAEnzymeMPIExt`. The complex
BLAS package is explicitly loaded separately and registers process-wide rules.

## Ordinary function boundary

Keep five choices distinct: AD activity, ownership, argument role, destination
mutation, and meaning of a replicated output. A workspace may require a shadow
without being a requested input gradient. A replicated input's preexisting
gradient must be preserved once, while only new local contributions are summed.
An intermediate all-reduce sums all incoming cotangents; a final logical output
seed is selected separately.

The [binding](../spec/bindings/julia-enzyme.md) shows the concrete prepare,
callable-operation and autodiff APIs. The
[generic public example](../examples/distributed-primitives-enzyme/README.md)
exercises custom storage and partial input activity.

## Mutation and lifetime

Overwrite and accumulation are different maps. Reverse of overwrite consumes
the destination cotangent; reverse of accumulation retains its old-destination
contribution. Both add the transposed transfer to the owner. Fixed metadata may
be borrowed, but numerical shadow writes must never reach primal storage.

Prepared operations own tags and communication buffers; the integration layer
keeps their runtime alive through reverse and closes plans before the runtime.
Communicator duplication isolates tags but does not reorder ownership. Runtime
shape checks do not prove topology identity. See
[communication](../spec/050-communication-adjoint.md),
[lifetime](../spec/060-resource-lifecycle.md) and
[integration obligations](../spec/070-application-integration.md).

## Optional explicit scheduling

Region Program nodes represent local regions, transfers and reductions, with
versioned effects and saved reverse state. This is useful for explicit staged
execution or a real opaque boundary, not a requirement for ordinary functions.
The original plan API remains a deterministic conformance oracle. See
[versioned execution](../spec/030-versioned-execution.md) and
[distributed state](../spec/040-distributed-state.md).

## Profiles and future work

Cartesian profiles define geometric neighbors and component wire order. A
future tensor profile needs independent index identity, ownership, redistribution
and factorization policies. Neither face transfers nor local BLAS imply tensor
redistribution support. GPU execution, async leases, checkpoint optimization,
rank failure recovery and automatic topology versioning need additional contracts
and tests. Existing numerical tests do not establish memory or scaling claims.
