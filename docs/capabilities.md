# Capability and validation map

Select an implementation before selecting a test command. A mathematical profile
defines obligations; it does not register an AD rule or install a runtime.
The rows below describe bounded implementations and their recorded evidence,
not a promise that arbitrary application objects are supported.

| Component | Implemented slice | Important limits | Validation entry point |
|---|---|---|---|
| [Julia SAIGA runtime](../spec/bindings/julia-enzyme.md) | Local Enzyme AD composed with blocking periodic face exchange and scalar allreduce; ownership, seeds, overwrite/add and gradient baselines | CPU real face buffers, width-one faces, reverse width one; no general topology/alias detector | Julia local and MPI launchers below |
| [Julia complex BLAS](../implementations/julia-complex-blas/README.md) | Native complex GEMM and two-vector dotc reverse rules | Local CPU strided storage, fixed GEMM coefficients, real loss, first order; no QR/SVD rule | Julia local launcher, or companion unit tests |
| [Serial complex linear algebra](../implementations/complex-linalg/README.md) | Complex product, Q-only thin QR and thin SVD; explicit JVP/VJP kernels and C++/Julia/Fortran Enzyme bindings | Compact complex128 CPU buffers; QR full column rank; SVD positive separated spectrum and phase-invariant losses; first order | Serial companion commands below |
| [MPI complex linear algebra](../implementations/mpi-complex-linalg/README.md) | Block-cyclic product, Q-only QR, thin SVD, physical adjoint and scalar sum; C++/Julia/Fortran AD, plus a C++ fixed-sample operator composition | Nonempty local layouts, compatible LP64 native libraries, supported rank/gauge/gap domain; replicated square factor cores; forward and reverse activity support differ | MPI companion command below |
| [Synthetic inverse action](../examples/inverse-quadratic-fortran/README.md) | A first-order serial inverse-action fixture with the solve outside operator AD | A bounded example of the proposed action contract, not an arbitrary solve derivative or MPI solver | Its separate build/test command below |

The MPI complex companion is opt-in. It does not register derivatives for all
MPI calls, arbitrary tensor classes, or the existing Julia halo API. Distributed
storage does not establish scalable memory: the factor rules replicate cores
of size `min(m,n)^2`, which are input-sized for square matrices.

## Validation commands

Run these commands from the repository root after following the corresponding
component README's dependency/setup instructions. Separate MPI providers and
LP64/ILP64 numerical libraries into compatible environments. These commands are
entry points, not a claim that every toolchain is already installed.

**Julia runtime and Julia complex BLAS:**

```sh
julia --startup-file=no --project=validation -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl --mpi
```

The MPI invocation also runs the local suite. It does not run the following
native companions or optional Fortran fixtures.

**Serial complex product/QR/SVD:**

```sh
bash implementations/complex-linalg/test_cpp.sh
OPENBLAS_NUM_THREADS=1 python3 implementations/complex-linalg/test/numerical.py
bash implementations/fortran-complex-linalg/test.sh
bash implementations/julia-complex-linalg/test.sh
```

**MPI complex product/QR/SVD:**

```sh
bash implementations/mpi-complex-linalg/test.sh
```

Configure the LLVM/Enzyme toolchain, ScaLAPACK, BLAS and Julia environment as in
the companion README. This suite runs 1/2/4-process language fixtures and checks
completion markers, derivatives, decomposition agreement and lifecycle behavior.

**Synthetic serial inverse action:**

```sh
bash examples/inverse-quadratic-fortran/build.sh
```

## Proposed contracts and general guidance

The [self-consistent response](../spec/profiles/self-consistent-response-v0.md),
[real spectral factor response](../spec/profiles/spectral-factor-response-v0.md),
[inverse quadratic action](../spec/profiles/inverse-quadratic-action-v0.md), and
[distributed tensor contraction](../spec/profiles/distributed-tensor-contraction-v0.md)
profiles do not certify a generic implementation of every described case.
The bounded companions above supply their own operation contracts and evidence;
do not transfer their results to a different gauge, spectrum, layout or solver.

[MPI portability](../skills/saiga-development/references/mpi-portability.md)
explains how to adapt other decompositions and schedules. It does not implement
all the collective patterns it describes. Higher derivatives, GPU execution,
general asynchronous schedules and arbitrary aliases require separate evidence.

## Evidence and publication

Read [generic validation](../validation/README.md) and each companion's results
for dated commands, toolchains and limits. Report a fresh execution separately
from inspecting existing logs or matching recorded source hashes.

Before publishing, validate the reviewed candidate file set with
`python3 validation/check_distribution.py`. This checks distribution structure
and local documentation references; it does not execute numerical conformance.
