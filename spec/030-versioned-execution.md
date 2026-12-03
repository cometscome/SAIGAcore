# Versioned In-place Distributed Execution

Status: exploratory v0.0; OPTIONAL explicit Region Program path

This document describes explicit scheduling, opaque stages and future replay
planning. It is not the default API contract. Ordinary Julia functions use
`010`/`020`: Enzyme handles local mutation/tapes and SAIGA handles distributed
primitives. Users do not annotate every local write with a logical version.

Physical storage may be mutated in place, but SAIGA models every active write as
a new logical version. A distributed program is an ordered sequence of local
stages, communication epochs, and reductions.

```text
U0 -> K1! -> U1 -> H1 -> K2! -> U2 -> H2 -> K3 -> J
```

Reverse execution must follow the exact transposed order:

```text
dJ -> K3* -> H2* -> K2* -> H1* -> K1* -> dU0
```

Ghost cotangents created by `K2*` belong to the owner version used by `H1`.
They must be folded before applying `K1*`; adding them to a later physical
version is incorrect even if the same buffer address is reused.

## Stage effect contract

Every local stage declares:

- read versions and regions;
- written versions and regions;
- overwrite, accumulate, or read-modify-write semantics;
- simultaneous (Jacobi), ordered (Gauss-Seidel), or pointwise update semantics;
- aliases between inputs, outputs, and scratch;
- the reverse-state policy: store, recompute, or custom pullback.

A nearest-neighbor stage that overwrites its input cannot be implemented as a
naive sequential loop when simultaneous semantics are declared. It needs an
input snapshot, a second output buffer, coloring, or another proven schedule.

## Communication epochs

In this execution model, MPI epochs use SAIGA's supplied adjoints rather than
asking Enzyme to derive them from the underlying MPI calls. This is a chosen
division of responsibility, not a claim about Enzyme's general MPI capabilities. Each
epoch records its field version, regions, neighbor mapping, tags, and buffer
lifetime. Reverse communication sends ghost cotangents back to their owners and
adds them to the matching version.

Application formulas may remain opaque, but communication epochs cannot be
hidden unless the application supplies the complete distributed pullback.

## Tape and recomputation

Saving every local input is correct but may multiply memory use by the stencil
arity and stage count. Recompute policies must checkpoint at communication
boundaries: replaying a local kernel alone is insufficient when its inputs came
from a halo epoch. Replayed MPI collectives and point-to-point epochs must retain
the same rank order and dependency structure.

## Nonblocking lifetime

An `Isend` source and `Irecv!` destination remain leased until request
completion. An in-place stage may not overwrite a leased region. A packed send
buffer decouples field mutation from the send lifetime, while direct-buffer
transport requires the scheduler to delay the conflicting write.
