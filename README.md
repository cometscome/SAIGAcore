# SAIGAcore

SAIGA (Scalable Automatic In-place Gradient Architecture) provides contracts,
reference implementations, conformance tests, and a development skill for
in-place distributed automatic differentiation.

An application keeps its own types and numerical formulas. A local AD backend
differentiates those formulas; SAIGA defines ownership, communication adjoints,
mutation semantics, output seeds, and resource lifetimes. This repository
contains reusable infrastructure and synthetic examples. Application-specific
adapters and external application source are not required.

## Start here

- [Collected skill topics](docs/skill-topics.md): reusable lessons across
  language bindings, ownership, solver boundaries, memory and MPI timing.

- [Development skill](skills/saiga-development/SKILL.md): implementing or reviewing
  an integration using the contracts and executable tests.
- [Specification index](spec/000-overview.md): language-neutral requirements and
  the distinction between implemented subsets and proposed profiles.
- [Architecture](docs/implementation-architecture.md): package layers and APIs.
- [Example map](examples/README.md): ordinary functions, custom fields, and the
  optional explicit Region Program.
- [Julia / Enzyme binding](spec/bindings/julia-enzyme.md): concrete backend settings.
- [Fortran contracts](spec/bindings/fortran.md): kinds, arrays, hidden state,
  aliases, ABI and validation for different Fortran applications.
- [Fortran / Enzyme guidance](spec/bindings/fortran-enzyme.md): backend-specific
  visibility, type information and scoped compiler adaptations.
- [Inverse-quadratic actions](spec/profiles/inverse-quadratic-action-v0.md):
  an implicit first-order boundary, with fermion actions and active operator
  coefficients as application-independent examples.
- [C++ / Enzyme tensor binding](spec/bindings/cpp-enzyme.md): requirements for native
  distributed operations, backend ABI checks and independent validation.
- [Complex BLAS companion](implementations/julia-complex-blas/README.md): optional
  generic complex GEMM and dotc reverse rules.

## Install the skill

Clone this repository into the workspace where SAIGA work will be performed.
Copy `skills/saiga-development` into your Codex skills directory, for example
`~/.codex/skills/saiga-development`, preserving any local modifications first.
Then invoke `$saiga-development` and identify this checkout as the SAIGA project.
Copy the complete skill folder, including `references/` for conditional
Fortran / Enzyme and distributed dense-tensor guidance. The skill locates specifications and tests in that
checkout; installing the skill does not install implementations or their
dependencies.

The skill is maintained in English and instructs the assistant to answer in
the user's language. It does not grant permission to publish, communicate, or
modify unrelated resources. It distinguishes new backend rules from existing
application derivative implementations and requires independent validation.

## Run the generic validation

The supplied validation environment pins Julia-compatible dependencies and
uses local package paths. Julia 1.12 is required for the complex BLAS companion;
the core package itself supports Julia 1.11 and later.

From the repository root:

```sh
julia --startup-file=no --project=validation -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl --mpi
```

The first test command covers logical-rank conformance, opaque numerical
functions, and complex BLAS. `--mpi` additionally launches the distributed
primitive cases and optional staged examples on 1, 2 and 4 MPI ranks. It needs
an environment that permits local MPI process communication. Compiling Enzyme
for each example can take several minutes.

`validation/LocalPreferences.toml` disables Enzyme's bitcode BLAS substitution
in this validation environment. The complex tests therefore exercise the
external-call rules without relying on that substitution. The companion does
not change a user's global preferences. See [validation notes](validation/README.md)
for results and limits.

## Repository contents

| Path | Purpose |
|---|---|
| `skills/saiga-development` | Development and review workflow |
| `spec` | Boundaries, ownership, communication, lifetime and integration contracts |
| `implementations/julia` | SAIGA Core, MPI extensions and Enzyme communication rules |
| `implementations/julia-complex-blas` | Optional local complex BLAS rules and tests |
| `profiles` | Cartesian implementation and proposed tensor-network profile |
| `adapters/reference-layouts` | Synthetic storage adapters for conformance |
| `kernel-kit/halo-stencil` | Independent mathematical oracle |
| `conformance` | Single-process reference tests |
| `examples` | Generic examples independent of external applications |
| `validation` | Pinned combined environment and test launcher |

## Scope

The implemented MPI subset is blocking CPU communication with width-one periodic
faces and scalar all-reduce, including overwrite/add destinations, input-gradient
accumulation and explicit logical output seeds. Complex BLAS support is local,
first-order, width-one reverse for real-valued losses with fixed coefficients.

The explicit Region Program is optional; ordinary numerical functions do not
need an application-wide handwritten pullback or new IR. General tensor redistribution,
GPU backends, arbitrary aliases, higher derivatives, general cache validity
and asynchronous failure recovery are not established by the current tests.
Numerical conformance is evidence for tested conditions, not a formal proof.
