# SAIGA Specification: Overview

Status: specification index; implemented subsets and exploratory designs coexist

The [capability map](../docs/capabilities.md) identifies the implementation,
supported slice and validation entry point for each path. In particular, the
optional serial and MPI complex-factorization companions are separate from the
Julia halo runtime and from the proposed real spectral-response profile.

## Reading this specification

The default path is an ordinary application function differentiated by a local
AD backend, with SAIGA rules at distributed operations. Read `010` and `020` for
that path, `050` for mathematical communication laws, and `060` for resource
lifetimes. `030` describes the optional explicit Region Program, not an
additional declaration burden for every application.

The complex copy/add law in `050` defines the real-loss cotangent convention;
it does not by itself implement a complex field adapter. `070` distinguishes
local updates from distributed validity. Optional complex BLAS support is a
separate local backend package, not a general complex MPI or GPU implementation.

Language-neutral requirements live in the numbered contracts. Concrete Julia
annotations and optional compiler settings are documented separately in
[the Julia / Enzyme binding](bindings/julia-enzyme.md). Runtime activity is an
optional backend setting, not a SAIGA requirement.
[Fortran contracts](bindings/fortran.md) cover language-specific kinds, storage,
state and ABI obligations; [Fortran / Enzyme guidance](bindings/fortran-enzyme.md)
separately describes backend visibility and audited lowering adaptations.
Neither document is a general Fortran AD runtime or a compiler support guarantee.

The proposed [inverse-quadratic action profile](profiles/inverse-quadratic-action-v0.md)
defines a first-order solver boundary and uses fermion actions as a common,
application-independent example. It includes active operator coefficients,
cache and cutoff semantics, solve accuracy, accumulation and validation.
The mathematical contract does not certify arbitrary solve VJPs or higher derivatives.

The proposed [self-consistent response profile](profiles/self-consistent-response-v0.md)
defines the derivative of a converged constrained solution, including response
residuals and distributed ownership. The
[spectral factor response profile](profiles/spectral-factor-response-v0.md)
defines a bounded real first-order SVD split JVP, spectral-domain checks and
forward parameter-direction semantics. Neither adds a generic runtime or
certifies higher derivatives.

The bounded [dense tensor contraction profile](profiles/tensor-contraction-v0.md)
separates local network contraction plus scalar reduction from future tensor
redistribution. It has no Cartesian halo requirement.

The [distributed tensor contraction profile](profiles/distributed-tensor-contraction-v0.md)
specifies proposed acceptance obligations for physical redistribution and
distributed products. See the [C++ binding guidance](bindings/cpp-enzyme.md).
These documents do not add a tensor runtime or certify a particular package.

For real application types, also read
[070: Application Integration Contracts](070-application-integration.md).
It separates numerical cotangents, fixed metadata, cache effects, topology
identity and borrowed resources, with explicit enforcement gaps. It adds no
mandatory application IR or metadata declaration language.

Keep four things separate: prerequisites, promised behavior, tests providing
evidence, and unsupported cases. A passing numerical test is evidence under
its tested conditions, not a formal proof for all inputs or backends. Missing
implementations must fail explicitly; a placeholder is never a successful
execution. No proof assistant or new execution IR is required by this workflow.

The requirement/test cross-reference is maintained in `050`; resource tests
are listed in `060`; integration evidence and missing tests are listed in `070`.
Historical test results in example READMEs carry dates.

## Scope

SAIGA specifies how a differentiable kernel boundary interacts with mutation,
distributed ownership, communication, saved state, and reverse execution.

An implementation can claim a tested subset only by naming its contracts,
backend, supported types, and test conditions. The whole specification is not
yet frozen. Conformance does not require a
particular programming language, AD engine, accelerator framework, or MPI
implementation.

## Initial concepts

- **Owned value**: a value for which one rank is responsible.
- **Ghost or halo value**: a local copy of a value owned elsewhere.
- **Active value**: a value through which derivatives propagate; this need not
  be an input whose final gradient was requested (a workspace can be active).
- **Constant value**: a value that participates in the primal computation but
  receives no cotangent.
- **Scratch value**: temporary storage whose contents do not survive the kernel
  boundary unless explicitly saved.
- **Shadow**: storage in which an active value's cotangent is accumulated.
- **Kernel boundary**: an AD entry or opaque operation boundary. Explicit
  mutation/version/tape declarations belong to the optional Region Program or
  opaque rules, not every ordinary application function.
- **Conformance profile**: a named set of required capabilities and tests.

## First conformance profile

`halo-stencil-v0` requires:

1. periodic owned/ghost decomposition;
2. forward halo exchange;
3. a nearest-neighbor stencil;
4. a globally defined scalar objective;
5. reverse accumulation from ghost cotangents to owners;
6. decomposition-independent objective and gradient;
7. agreement with directional finite differences.

This initial logical-rank profile remains an oracle, not the complete public
MPI/Enzyme acceptance suite. See `050` for the newer executable cases.
