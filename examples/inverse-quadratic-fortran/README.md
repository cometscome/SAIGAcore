# Inverse quadratic action without differentiating CG

This synthetic experiment evaluates S=Re(phi^dagger (D^dagger D)^(-1) phi)
using native CG, then differentiates only
`B(U)=-2 Re(eta^dagger D(U) chi)` with saved eta and chi held fixed.
It tests the [proposed inverse-quadratic contract](../../spec/profiles/inverse-quadratic-action-v0.md).
It is not a physical Dirac operator, a generic solver rule or an MPI integration.

`bilinear_ad.f90` contains a 6x6 complex operator parameterized by two complex
values, the real bilinear scalar and its Enzyme call. Only this translation
unit is compiled with the Enzyme plugin. `test_inverse.f90` contains primal CG
and the test driver and is compiled separately without that plugin or LTO.
The solver implementation is therefore absent from the AD input, including
its iteration and stopping logic. There are no hand-coded operator derivatives
or type-metadata workarounds in this fixture.

## Run

Use the existing pinned [compiler toolchain setup](../../toolchains/llvm-enzyme/README.md)
if the tools are absent. From this directory:

```sh
bash build.sh
```

`SAIGA_FORTRAN_TOOLS` selects the toolchain root (default
`/tmp/saiga-fortran-tools`). `INVERSE_QUADRATIC_BUILD` overrides the ignored
build directory. Builds record the actual compiler and Enzyme revision.
This fixture was tested with Flang/LLVM 21.1.8 and Enzyme
`6d31bfedec0202322bb29e7f3130817680bac66c` on CPU at -O2.

## Results recorded 2026-12-03

All checks passed. CG converged in six iterations with a true relative
normal-equation residual of 1.93e-16. The true action was 1.7210733246056846;
the derivative-only scalar was -3.4421466492113692. Their different values
are intentional: return the true action to an energy/acceptance calculation.

The complete-action reference uses a fresh pivoted dense solve of D^dagger eta
= phi at every perturbed input, then takes ||eta||^2. It shares the synthetic
operator formula with CG, but not the solver algorithm. This checks inverse
quadratic differentiation; it does not independently validate a lattice
stencil or Dirac implementation.

| Central-difference step | Max scaled AD-FD error, all four real coordinates |
|---|---:|
| 1e-3 | 4.72e-10 |
| 1e-4 | 4.91e-12 |
| 1e-5 | 2.19e-11 |

Acceptance uses `abs(AD-FD)/(1+abs(FD)) <= 2e-7` and rejects nonfinite errors.
Separate checks compare fixed-vector bilinear finite differences, preserve
saved input vectors, exercise two reverse calls with seed 0.37 and a nonzero
gradient baseline, and reject a deliberately nonconverged one-iteration solve
before modifying the gradient. Solver-call instrumentation also confirms no
solver call occurs during the explicit bilinear reverse.

A relative CG tolerance of 1e-2 stops after five iterations: true residual
6.23e-3, maximum complex-component gradient difference from the tight result
5.82e-4. Tolerances 1e-6 and 1e-12 both take six iterations and give the same
result here. This is a small conditioning-specific example, not a general
bound relating tolerance and force error.

[Run output](results/run.txt) and [provenance](results/provenance.json) record
the executed fixture. Physical-operator AD, COMMON/module-state support, delayed
reverse, mutation rejection, preconditioners, active phi/coefficients, higher
derivatives and MPI remain untested. No performance or memory claim is made.
