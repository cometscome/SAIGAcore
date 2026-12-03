# Opaque Application Contract

Status: ordinary-function contract, with a separate optional opaque/Region path

An application may keep both its state representation and local numerical
formula outside SAIGA. Opacity does not remove the structural information
needed for distributed reverse execution.

## Required state capability

An opaque state adapter for the current halo profile provides:

- owned and ghost extents;
- read/write access through application-owned functions;
- construction and zeroing of a compatible shadow;
- addition into owned and ghost cotangents;
- packing, forward-copy unpacking, and reverse-add unpacking for a real MPI
  transport.

SAIGA Core must not inspect application storage fields to obtain this information.
Other profiles require only their own capabilities: a local tensor contraction
followed by scalar reduction needs no owned/ghost packing adapter.

## Ordinary application: the default path

The application supplies its type and normal primal function. Communication
occurs through injected callable operations. The integration layer prepares
those operations, supplies activity/ownership/output annotations, and keeps
plans alive through reverse. A mutable intermediate workspace needs a shadow
when derivatives propagate through it, even if its initial value is not a
requested differentiation input.

This path does NOT require per-kernel footprints, a hand-written application
pullback, explicit logical versions, or application-managed local tapes.
The local AD backend differentiates the computation and manages its required saved
values. The adapter only connects storage and communication capabilities.
For the periodic 2D profile, `owned_shape` gives lattice extents and
`component_shape` gives logical components per site; their packing contract is
specified in `050`. Neither exposes the local formula.

Module opacity means SAIGA does not interpret the formula. It does not mean
the AD backend can differentiate a binary function whose body and derivative rule are
both unavailable.

## Optional explicit regions or opaque operations

The following declarations apply when SAIGA is asked to plan explicit stages,
insert communication from dependencies, or integrate an AD-opaque operation.
They are NOT requirements on the default ordinary-function path.

An opaque operator provides:

1. a footprint when communication is to be derived from local dependencies;
2. a callable primal entry point, or an application-provided pullback;
3. mutation and workspace declarations;
4. output ownership and reduction semantics.

For nonlinear or mutating operators, the forward boundary also returns a tape
or recomputation token containing the primal information needed by reverse.
The tape representation may be bridge-owned and does not reveal the formula.

The callable's formula may remain private. The AD backend can differentiate the entry
point without SAIGA interpreting that formula. If neither a differentiable
callable nor a pullback is provided, gradient construction is impossible.

If communication is generated from a footprint, that footprint cannot be
private. If the application explicitly calls a prepared exchange operation,
the operation's route supplies the communication information instead. Formula
opacity and dependency opacity are different concepts.

## Module boundary

The recommended composition has three layers (modules in the Julia binding):

```text
Application module: custom type + private formula + public capabilities
SAIGA contracts:     ownership + distributed operation semantics
Bridge/extension:    adapters + MPI operations + AD rules/driver
```

The application module should not need to import Enzyme, MPI, or the full SAIGA
implementation. A bridge may be distributed by either the application or
SAIGA.

Within the bridge, distinguish storage adapters from execution bindings.
Storage methods pack/copy/add cotangents and optionally reconstruct their
communication view. Bindings select and align communicators, prepare operations
and control resource lifetime. Neither needs application-specific local
derivative formulas when the backend can differentiate the primal operation.
See [070](070-application-integration.md) for field roles, topology alignment,
partial cache updates, integration evidence and current enforcement gaps.

Module opacity is an interface property, not a confidentiality guarantee in
languages with reflection. A binary-only operator follows the same structural
contract but must expose either an AD-compatible callable ABI or its pullback.

## Evidence and limits

`examples/distributed-primitives-enzyme/test/application_only.jl` runs the
application without SAIGA/MPI/Enzyme. `custom_type_mpi_case.jl` and
`cartesian_2d_mpi_case.jl` test adapter connection, workspace shadows and gradients.
`matrix_components_mpi_case.jl` additionally checks component order and mixed
physical layouts against labelled transfers and independent finite differences.
This does not establish support for arbitrary aliasing, binary-only kernels,
devices or activity annotations. Explicit regions remain exploratory; local
tape allocation is not a promise of allocation-free reverse execution.
