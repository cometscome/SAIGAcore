# Generic example map

The primary integration path is an ordinary application function differentiated
by Enzyme with injected callable communication operations. The application
imports neither SAIGA nor its AD/MPI backends. Synthetic fields in these examples
exercise reusable integration contracts without an external application package.

| Example | Purpose |
|---|---|
| [Distributed primitives](distributed-primitives-enzyme/README.md) | Public package API; arrays, custom fields, matrix components, mixed metadata, mutation, output seeds and resource checks |
| [Opaque module](opaque-module/README.md) | Hidden formulas and custom storage with logical-rank transport; retained boundary oracle |
| [Opaque multistage MPI](opaque-multistage-mpi/README.md) | Explicit saved stages and reversed MPI epochs; diagnostic comparison |
| [Derived field MPI](derived-field-enzyme-mpi/README.md) | Optional Region Program for a producer followed by a stencil |
| [Halo walkthrough](halo-stencil-walkthrough.jl) | Inspect the mathematical halo adjoint |
| [Plan walkthrough](saiga-plan-walkthrough.jl) | Compare synthetic storage layouts through the original plan API |
| [LTK Fortran / Enzyme](ltk-fortran-enzyme/README.md) | Optional external-application local-AD experiment: unchanged gauge code, type-metadata bridge and independent finite differences; no MPI |

Prefer the distributed-primitives example for ordinary application integration.
Use the explicit Region Program when scheduling, saved versions or a genuinely
opaque boundary needs it. A separate Julia module alone does not make numerical
code opaque to Enzyme. None of these examples requires a whole-application
custom derivative.

The repository-level [validation launcher](../validation/runtests.jl) uses one
pinned environment for these examples. Individual example READMEs also describe
their local environment commands. Historical dated results in those READMEs are
separate from the [current publication checks](../validation/README.md).
The optional LTK example has its own pinned Fortran toolchain and test commands;
it is not run by the Julia validation launcher and does not vendor LTK sources.
