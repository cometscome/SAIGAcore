# MPI Resource Lifecycle

Status: implemented blocking baseline v0.1

## Assumptions and evidence

All ranks participate in the same collective lifecycle order. These checks
are not a general distributed failure-recovery protocol.

| ID | Guarantee | Test in `examples/distributed-primitives-enzyme/test/` | Limit |
|---|---|---|---|
| R-COMM | Default communicator isolates tag namespace | `transfer_semantics_mpi_case.jl` | No rank fault recovery |
| R-TAGS | Reject exhausted tag allocation | `transfer_semantics_mpi_case.jl`, `cartesian_2d_mpi_case.jl` | No tag recycling |
| R-BUFFER | Reuse prepared communication data buffers | Scalar and matrix Cartesian cases | MPI requests and AD may allocate |
| R-CLOSE | Close plans before runtime; reject use after close | `transfer_semantics_mpi_case.jl`, scalar Cartesian case | Requires coordinated rank behavior |
| R-ACTIVITY | Optional runtime-activity mode rejects aliased transfer storage and rank-varying activity before mutation/traffic | `runtime_activity_mpi_case.jl` | Opt-in adapter checks, not arbitrary alias detection or schedule recovery |

These are numerical/runtime tests, not formal proofs. Internal allocation
identity checks are implementation regression tests; routing/adjoint checks
are public semantic conformance tests. A future backend need not expose the
same internal fields to satisfy the same semantic contract.

## Current Julia/MPI binding: runtime ownership

The following method names, tag counts and diagnostics settings describe the
current implementation, not universal APIs required of other languages. The
common obligations are resource ownership, a valid lifetime through reverse,
and safe completion/closure of dependent operations.

`SAIGA.prepare(comm)` duplicates the supplied MPI communicator by default.
The duplicate isolates SAIGA point-to-point tags from unrelated application
traffic. Passing `duplicate_communicator=false` creates a borrowed runtime;
closing it does not free the application communicator.

Communicator duplication and halo preparation are collective operations. Halo
preparation checks that all ranks selected the same destination-update
semantics.

Duplication isolates communication contexts but preserves rank order; it does
not align a different application coordinate convention. An integration may
first create an ordered communicator, duplicate it for the runtime, then free
the intermediate communicator. Field copies and communication shadows may
borrow an application communicator; they do not each free it. Its owner keeps
it alive while borrowed field metadata is used, including reverse. See [070](070-application-integration.md)
for topology identity and shadow-view obligations. There is no general runtime
tracking of application-owned borrowed resources yet.

## Prepared operation ownership

A prepared periodic 1D halo:

- reserves four distinct tags from its runtime (two forward, two reverse);
- rejects a reservation beyond `MPI_TAG_UB`;
- lazily allocates four field-adapter communication buffers;
- reuses those buffers across blocking forward and reverse calls;
- rejects reuse with a different field or adapter type; and
- rejects reentrant use of the same plan.

The operation remains mathematically atomic: internal nonblocking sends and
receives are completed by `MPI.Waitall!` before `exchange!` returns. Explicit
asynchronous request/buffer leases are not part of this baseline.

A periodic 2D plan owns two such face-pair operations (eight tags and eight
data buffers). It eagerly allocates buffers at prepare and includes component
shape and neighbor face-size validation as specified in `050`. Its extra
validation collectives currently execute in all diagnostics modes. Buffer
reuse does not imply allocation-free execution or a peak-memory bound.

## Closing order

Prepared operations are closed before their runtime:

```julia
close(plans.halo)
close(plans.objective_sum)
close(runtime)
```

`diagnostics=:strict` collectively checks all ranks and rejects closing a
runtime while any rank still has a prepared operation open. Calls through a
closed plan or runtime fail before entering MPI. Closing an object more than
once is harmless.

`ExchangeOperation(plan)` and `AllreduceSumOperation(plan)` borrow their plans.
They allocate no additional MPI resources and do not own or close the plans.
The integration layer keeps plans open until all forward and reverse calls
finish, then closes them explicitly. A callable referencing a closed plan is
invalid, just like a direct primitive call with that plan.

The current baseline does not yet pool MPI request objects, recover from a
rank-local exception after only some ranks enter a collective, or expose an
asynchronous API. Those require a cross-rank failure protocol and explicit
request/buffer lease lifetimes.

## Prepared native operations: proposed requirements

A prepared distributed operation must retain immutable route metadata,
communicators and native library descriptors through reverse. Explicit close
must reject live reverse leases before freeing resources; distinguish this
requirement from destructor-time or fault-recovery guarantees.

Holding a plan alive does not preserve numerical input values. Save or recompute
the operands required by nonlinear reverse operations. Validate this by mutating
caller inputs and reusing primal scratch between augmented forward and reverse.
Borrowed resources remain owned by the application. Teardown must release
operations and library contexts before their communicators and MPI runtime.

Leases do not imply allocation-free or low-memory execution: local copies,
cotangents, packing buffers and saved operands need separate measurements.
These requirements do not themselves implement a native tensor runtime.
