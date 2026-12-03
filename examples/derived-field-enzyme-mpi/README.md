# Derived-field whole-array Enzyme MPI experiment

This is the canonical region-program example for the proposed SAIGA/Enzyme
boundary:

```text
U
 -> Enzyme differentiates the complete local `make_q!` array loop
 -> SAIGA performs an MPI halo epoch for the derived field Q
 -> Enzyme differentiates the complete local stencil/objective array loop
 -> SAIGA performs the MPI sum reduction
```

The reverse schedule is:

```text
root objective seed broadcast
 -> Enzyme reverse of the stencil/objective loop
 -> transpose of the Q halo copy
 -> Enzyme reverse of the producer loop
```

The example also exposes the complete distributed primal as
`saiga_objective(plan, u, parameters)`. The plan contains only topology and
communication; numerical parameters are explicit arguments so that they may be
`Const` or `Active` independently. An Enzyme custom rule implements
`augmented_primal` by calling SAIGA's split forward executor and implements
`reverse` by calling its distributed reverse executor. Consequently an outer
Enzyme invocation works:

```julia
du = zeros(eltype(u), length(u))
value = enzyme_value_and_gradient!(du, plan, u, parameters)
```

The wrapper calls:

```julia
Enzyme.autodiff(
    Enzyme.ReverseWithPrimal,
    saiga_objective,
    Enzyme.Active,
    Enzyme.Const(plan),
    Enzyme.Duplicated(u, du),
    Enzyme.Const(parameters),
)
```

Enzyme therefore composes with SAIGA as one differentiable distributed
primitive; it does not differentiate Region Program dictionaries, scheduling
logic, or MPI semantics directly. The custom reverse rule accumulates into the
application-provided `du`, including when it already contains another gradient
contribution.

The same Region Program is exercised with four execution-time activity
signatures:

```text
u              parameters       requested cotangents
Duplicated     Const            du
Const          Active           dparameters
Duplicated     Active           du and dparameters
Const          Const            no reverse schedule
```

The custom `augmented_primal` derives a Core `DerivativeRequest` from these
Enzyme annotations. A replicated active parameter receives one local
contribution per rank; the custom reverse rule applies `MPI.Allreduce` before
returning its immutable `DerivedParameters` cotangent. A constant-only call is
lowered by Enzyme to a `Const` return rule and executes no SAIGA reverse nodes.

There are no site-wise derivative calls and no hand-written stencil gradient
scatter in the bridge. Enzyme receives entire mutating array functions and
accumulates both owned and ghost entries of `dQ`; the bridge only folds ghost
cotangents into their MPI owners.

The application module imports neither SAIGA, Enzyme, nor MPI. `SAIGA Core`
validates and executes four logical nodes. The Cartesian profile owns the
periodic MPI halo and its transpose. The bridge knows the callable boundaries,
their footprints, activity, and reverse-state policy.

`q_owned` and `q_ready` are separate logical values but alias one physical
array. The explicit version boundary lets Core place `halo_q` and `halo_qᵀ`
correctly around an in-place update without prescribing the array type.

Run the real-MPI conformance cases with:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

The launcher runs one, two, and four ranks and compares the distributed Enzyme
gradient with a centered finite difference of the serial global objective.

## Observed result

Tested with Julia 1.12.6, Enzyme 0.13.199, and MPI.jl 0.20.26. Each of the
one-, two-, and four-rank cases passes twenty-one checks: global primal agreement,
all-component finite-difference gradient agreement, creation and consumption
of ghost cotangents, the expected Q/V storage extents, and exact forward,
reverse, and node-kind schedules. It additionally checks that the outer Enzyme
custom-rule result equals direct SAIGA reverse mode and that pre-existing
cotangents are accumulated rather than overwritten. Parameter-only and joint
field/parameter derivatives are checked against centered finite differences,
including the replicated-parameter reduction. The all-constant case is checked
against the same primal value.

This prototype calls `Enzyme.autodiff(Reverse, ...)` during the reverse
schedule, so each local primal region is replayed. The application functions
are pure apart from their declared output writes, making replay valid here. A
production implementation should choose explicitly between an Enzyme split
forward/reverse tape and checkpointed recomputation at each communication
boundary.

The result establishes that SAIGA does not need a hand-written site pullback or
stencil scatter for this pattern. Q must remain visible as an opaque distributed
region-boundary value because it is communicated; the two numerical formulas
and all local derivative propagation can remain Enzyme-owned.

This is still a correctness experiment rather than the final QCD memory model.
Although `du` is supplied and accumulated in place at the outer API, the
current callbacks allocate Q/V and their local shadows and Core uses
`Dict{Symbol,Any}`. The next lowering step must replace these with a typed
prepared program and user-provided/reused workspace, or fuse Q/V when their
materialization is unnecessary.
