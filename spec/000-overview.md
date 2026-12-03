# SAIGA Specification: Overview

Status: specification index; implemented subsets and exploratory designs coexist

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
optional backend setting, not a SAIGA requirement. The experimental
[Fortran / Enzyme binding](bindings/fortran-enzyme.md) validates local AD through
unchanged LTK numerical code under the [serial Wilson profile](profiles/wilson-gauge-serial-v0.md).
It includes a version-specific LLVM type-metadata bridge, not a Fortran MPI
runtime or a general second-language implementation of SAIGA.

The bounded [dense tensor contraction profile](profiles/tensor-contraction-v0.md)
separates local network contraction plus scalar reduction from future tensor
redistribution. It has no Cartesian halo requirement.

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
