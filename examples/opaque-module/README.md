# Opaque application module experiment

> This is a focused capability-boundary experiment, not the canonical public
> API. See the [redesigned example map](../README.md).

This example asks how SAIGA can support an application-defined field and an
operator whose numerical formula is not visible to SAIGA.

The code is split into three layers:

```text
HiddenApplication.jl
  SecretField + private storage + private nonlinear formula
          |
          | public state port, footprint, callable
          v
HiddenApplicationBridge.jl
  SAIGA adapter + Enzyme local pullback
          |
          v
SAIGA.jl
  logical halo forward/reverse and plan execution
```

The application module imports neither SAIGA nor Enzyme. The bridge never
accesses `SecretField` fields and never calls the private formula. It delegates
storage operations through `StatePort` and gives the public callable directly
to Enzyme.

The bridge stores each local call's primal arguments in an `OpaqueForwardTape`.
This exposed a necessary SAIGA contract: nonlinear hidden operations must return
either saved reverse state or a recomputation capability; their output alone is
not sufficient for reverse mode.

The operation footprint remains visible. This is mandatory because SAIGA must
know which remote values need forward halos and where ghost cotangents must be
returned in reverse.

"Hidden" here means API opacity, not a security boundary: Julia reflection can
inspect object fields and lowered code. For a proprietary binary, the same
contract would expose a C-callable entry point and either an Enzyme-compatible
binary body or an application-provided pullback.

This first version uses SAIGA's deterministic logical-rank transport. The
canonical `derived-field-enzyme-mpi` example now demonstrates the corresponding
region boundary with real MPI, without changing its hidden application module.

Run:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```
