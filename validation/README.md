# Generic validation

Run commands from the repository root with Julia 1.12:

```sh
julia --startup-file=no --project=validation -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl --mpi
```

The environment pins Enzyme 0.13.221 and MPI.jl 0.20.29. Its relative local
package paths resolve the implementations in this checkout. The lockfile
records the full resolved dependency set. The Enzyme preference disables
bitcode BLAS substitution only in this environment; no application package is
needed for these tests.

The local launcher runs four mathematical/core conformance suites, an opaque
synthetic application, and the complex BLAS unit suite. The MPI launcher adds
eight generic primitive cases on 1/2/4 ranks and two explicit-stage examples on
the same rank counts. Each subprocess uses the validation environment through
`SAIGA_TEST_PROJECT`. Local MPI sockets must be permitted by the execution host.

For only the MPI primitive suite:

```sh
SAIGA_TEST_PROJECT="$PWD/validation" julia --startup-file=no --threads=1 \
  --project=validation examples/distributed-primitives-enzyme/test/runtests.jl
```

## Interpretation

Tests compare labelled transfer destinations, adjoint laws, independent serial
references and finite differences. They also exercise nonzero gradient
baselines, partial activity, overwritten workspaces, component layouts, fixed
metadata, aliases and resource rejection. A passed launcher entry means the
corresponding subprocess passed; it is not a count of mathematical features.

Complex BLAS tests use both real and imaginary coordinates, both supported
precisions, transpose/conjugation flags, saved values and rejection before
mutation. Their 1,709 assertions do not establish GPU, higher derivatives or
complex MPI support. Local tape and buffer allocation are not performance or
memory-efficiency guarantees.

The publication check results below are dated evidence. Repeat the relevant
suites after modifying numerical code, contracts or dependency versions;
validating the skill's formatting alone does not validate AD behavior.

## Publication validation — 2026-12-03

Executed with Julia 1.12.6, Enzyme 0.13.221, MPI.jl 0.20.29, MPICH 5.0.2
and OpenBLAS ILP64, with Enzyme bitcode replacement disabled.

| Suite | Result |
|---|---|
| Halo stencil / adapter independence / Region Program / Cartesian contracts | 17 / 96 / 18 / 7 assertions passed |
| Opaque application and nonlinear operator | 6 + 17 assertions passed |
| Complex GEMM and dotc | 1,709 assertions passed |
| Local launcher | 6/6 subprocesses passed |
| Distributed primitives | 24/24 subprocesses passed: eight cases on 1/2/4 ranks |
| Opaque multistage MPI | Diagnostics 3/3; 8 assertions per rank on 1/2/4 ranks; launcher 3/3 |
| Derived-field MPI | 21 assertions per rank on 1/2/4 ranks; launcher 3/3 |

The local launcher and each of the three MPI launchers were run separately.
MPI checks used a host context allowing local sockets; a restricted sandbox
could not start MPI processes. All completed numerical suites passed.

[Machine-readable results](results.json) record suite totals and SHA-256 hashes
of the tested Julia sources, package environments, and preferences. Counts in
this table include nested tests and should not be summed as independent coverage.
