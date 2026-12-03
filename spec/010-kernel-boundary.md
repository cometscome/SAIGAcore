# Differentiable computation boundary

Status: language-independent contracts, with a tested Julia binding and an
experimental serial Fortran local-AD binding; a separate bounded C++ prepared
tensor binding is documented in `bindings/cpp-enzyme.md`.

## Five separate decisions

For each execution, distinguish:

1. **Activity:** through which numerical values must derivatives propagate?
2. **Ownership:** is a logical value partitioned, replicated, or rank-local?
3. **Role:** is it a requested input, an intermediate workspace, or a resource?
4. **Mutation:** which values are overwritten, accumulated into, or preserved?
5. **Output meaning:** which physical output copies represent the objective,
   and where does its logical cotangent seed enter?

A workspace can require cotangent storage even though its initial value is
not a requested differentiation input. Fixed indexing metadata can describe
active numerical storage; making a coordinate map fixed does not make its
referenced numerical values constant. No particular annotation type or
programming language is prescribed here.

## Ordinary functions remain the default

The application provides ordinary primal computations and calls injected
distributed operations. The integration layer prepares those operations,
selects differentiation inputs and output semantics, provides compatible
cotangent storage, and keeps borrowed resources alive through reverse.

The local AD backend differentiates visible numerical code and manages saved
or recomputed local values. SAIGA supplies the semantics and reverse execution
of distributed boundaries. No per-kernel footprint, application-wide hand
pullback, mandatory execution IR, or compiler-specific runtime activity mode
is required by this contract. A binary-only operation still needs a supported
AD interface or a derivative rule; formula opacity to SAIGA does not remove
that backend requirement. See [020](020-opaque-application-contract.md).

## Numerical storage and views

A field adapter connects application storage to the capabilities required by
the selected operation profile. A halo profile needs owned/ghost access and
copy/add packing; a scalar reduction of a local contraction does not need a
halo adapter. Lattice faces must not become a universal tensor requirement.

For a supported fixed view:

- the map from logical indices to storage is valid and unchanged through
  forward/reverse, or its needed state is explicitly saved;
- reads observe the original numerical storage, not a disconnected copy;
- cotangents follow the same map into the corresponding shadow, adding when
  several reads refer to one location;
- writable cotangent storage does not alias primal numerical storage;
- numerical cotangents are initialized separately from fixed metadata,
  caches and borrowed resources.

Shared read-only metadata is permitted. General mutable aliases, overlapping
primal/shadow storage, active topology and active view coefficients are not
established by this fixed-view profile. A fixed map may contain run-time sizes;
it need not be encoded in compile-time types. Language bindings decide how to
represent it so their AD backend can analyze the requested activity pattern.
See [070](070-application-integration.md) for integration obligations and gaps.

## Composition and accumulation

The reverse of an all-reduce sum sums cotangents from **all** uses of the
replicated result. Choosing one final objective seed is a separate output
boundary decision; primitives must not discard non-root contributions.

For a replicated input with an already assembled gradient `g0`, a new reverse
execution produces `g0 + sum(local_delta)`, not `sum(g0 + local_delta)`.
Repeated execution therefore needs a defined distinction between a completed
baseline and new contributions. Workspace initialization must not erase a
requested input's existing gradient.

Transfer destination updates are also mathematical semantics. Overwrite
consumes and clears the destination cotangent; accumulate preserves sensitivity
to the old destination. Both transpose the route by adding to source owners.
The exact laws and complex inner-product convention are in
[050](050-communication-adjoint.md).

## Resources, bindings and evidence

Plans and buffers remain valid until reverse has consumed them. Runtime
closure must respect outstanding operation lifetimes; ordinary in-place code
does not imply allocation-free or low-memory reverse. See
[060](060-resource-lifecycle.md).

The [Julia / Enzyme binding](bindings/julia-enzyme.md) documents annotations,
adapter method names and optional backend settings. The experimental
[Fortran / Enzyme binding](bindings/fortran-enzyme.md) has separate local-AD
evidence and does not implement the MPI driver. Neither binding establishes
support for other languages or untested profiles. Cross-language fixtures should share explicit input values or
generation formulas, logical index/ownership maps, expected values/gradients,
tolerances and rejection conditions—not compiler-specific shadow object types.
