# Reusable skill topics

This distribution collects general lessons from integration work without
including application-specific adapters, source audits, benchmark results or
reports. Start with the [development skill](../skills/saiga-development/SKILL.md).
Instructions are not evidence that every described capability is implemented.
Use the [capability and validation map](capabilities.md) to distinguish the
Julia runtime, optional companions and proposed operation profiles.

| Topic | General contract or guidance |
|---|---|
| Ordinary application functions versus optional explicit execution IR | [Kernel boundary](../spec/010-kernel-boundary.md), [opaque calls](../spec/020-opaque-application-contract.md) |
| Numerical values, metadata, caches, aliases and borrowed shadow views | [Application integration](../spec/070-application-integration.md) |
| Logical seeds, owner-add/overwrite, complex pairings, replicated baselines | [Communication adjoints](../spec/050-communication-adjoint.md) |
| Adapting to row/column, halo, sample or asynchronous MPI parallelization | [MPI portability decision procedure](../skills/saiga-development/references/mpi-portability.md) |
| Plans, saved numerical operands, buffer leases and communicator lifetime | [Resource lifecycle](../spec/060-resource-lifecycle.md) |
| Fortran kinds, hidden state, descriptors, ABI and lowering | [Language contract](../spec/bindings/fortran.md), [Enzyme guidance](../spec/bindings/fortran-enzyme.md) |
| Inverse quadratic actions, fixed sources, active caches and true residuals | [Operation contract](../spec/profiles/inverse-quadratic-action-v0.md) |
| Converged self-consistent solutions versus finite iterations | [Response contract](../spec/profiles/self-consistent-response-v0.md), [skill guidance](../skills/saiga-development/references/self-consistent-response.md) |
| SVD null spaces, spectral gaps, forward MPI directions and thermal validation | [Spectral response contract](../spec/profiles/spectral-factor-response-v0.md), [skill guidance](../skills/saiga-development/references/spectral-response.md) |
| Complete downstream phase invariance versus fixed-sample randomized composition | [Randomized spectral guidance](../skills/saiga-development/references/randomized-spectral-response.md) |
| Native C++ object rules, nested reverse, loop lifetimes, recomputation, alias returns and prepared composition | [Binding guidance](../spec/bindings/cpp-enzyme.md), [skill procedure](../skills/saiga-development/references/distributed-tensor-enzyme.md) |
| Logical/physical tensor maps and distributed contraction acceptance | [Proposed profile](../spec/profiles/distributed-tensor-contraction-v0.md) |
| View/activity failures and local backend diagnostics | [Skill procedure](../skills/saiga-development/SKILL.md), [Julia binding](../spec/bindings/julia-enzyme.md) |
| Complex product, Q-only QR and thin SVD JVP/VJP across C++/Julia/Fortran | [Shared implementation and tests](../implementations/complex-linalg/README.md), [skill guidance](../skills/saiga-development/references/complex-primitive-ad.md) |
| MPI complex product/QR/SVD, replicated factor seeds and frozen-sample RSVD | [MPI companion and tests](../implementations/mpi-complex-linalg/README.md), [shared primitive guidance](../skills/saiga-development/references/complex-primitive-ad.md) |
| Opaque complex BLAS primitives and saved operands | [Optional generic companion](../implementations/julia-complex-blas/README.md) |
| Matched AD benchmarks, wrapper/tape costs and operation-level rule boundaries | [Performance guidance](../skills/saiga-development/references/ad-performance.md), [Julia diagnostics](../spec/bindings/julia-enzyme.md#performance-diagnostics) |
| Cross-package input maps, finite-resolution accuracy and warm-start response acceptance | [Performance comparison guidance](../skills/saiga-development/references/ad-performance.md#establish-comparable-work) |
| Numerical warm starts versus runtime warmup; audit solver reinitialization inside the original entry | [Performance comparison guidance](../skills/saiga-development/references/ad-performance.md#establish-comparable-work) |
| Memory accounting and matched MPI speed measurements | [Integration obligations](../spec/070-application-integration.md), [measurement guidance](../skills/saiga-development/references/fortran-enzyme.md) |

## What belongs in the shared skill

Generic content only is a standing policy for this distribution, including
requests to publish all changes. Keep target-application names, APIs, storage
conventions, adapters, workarounds and experimental results in the separate
integration workspace. Do not restore excluded application material during a
bulk synchronization. Generalization requires removing application assumptions,
not merely replacing names; a lesson must remain valid under its stated
preconditions when the target application changes.

Promote reusable mathematical laws to the specifications, language/ABI issues to
bindings, and conditional decision procedures to skill references. A compiler
workaround must retain its actual preconditions and require revalidation; do not
turn one application's layout, coefficient name or rank convention into a
universal rule. Record only the tested or proposed scope and distinguish them.

Generic, synthetic examples may supply executable evidence without external
application code. See the [example index](../examples/README.md) and
[generic validation](../validation/README.md). Application-specific evidence
remains in the integration workspace and is not part of this distribution.
Installing the skill does not install its toolchain or certify its proposals.

Thermal preparation through cached gates: [response guidance](../skills/saiga-development/references/self-consistent-response.md#thermal-preparation-and-cached-evolution-operators) distinguishes energy AD1 from free-energy AD2, fixed-step parameter families, physical initial spectra and tutorial reproduction evidence. This is guidance, not a new thermal runtime.
