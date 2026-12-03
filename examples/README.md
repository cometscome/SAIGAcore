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
| [Inverse quadratic / Fortran](inverse-quadratic-fortran/README.md) | Synthetic first-order inverse-action boundary: native CG outside AD, Enzyme on an operator bilinear; proposed contract, no MPI support |
| [LTK fermion and HMC](ltk-fermion-enzyme/README.md) | Wilson–clover inverse-action AD with primal-only CG, active U/Csw, 2^4 and 4^4 finite differences, paired HMC and timing |
| [CCS QCD Clover / Enzyme / MPI](ccsqcd-enzyme/README.md) | Original BiCGStab outside AD; gauge/kappa/mass inverse-action derivatives, complex corner halos, 1/2/4-rank composition and scoped memory measurements |

Prefer the distributed-primitives example for ordinary application integration.
Use the explicit Region Program when scheduling, saved versions or a genuinely
opaque boundary needs it. A separate Julia module alone does not make numerical
code opaque to Enzyme. None of these examples requires a whole-application
custom derivative.

The repository-level [validation launcher](../validation/runtests.jl) uses one
pinned environment for these examples. Individual example READMEs also describe
their local environment commands. Historical dated results in those READMEs are
separate from the [current publication checks](../validation/README.md).
The optional Fortran examples have separate build/test commands and share the
LTK example's pinned toolchain setup. They are not run by the Julia validation
launcher and do not vendor LTK sources. The CCS fixture separately vendors its
small BSD-licensed benchmark archive with a checked hash and retained license.
