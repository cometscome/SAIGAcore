# Fortran / Enzyme integration

Read this when extending SAIGA to Fortran, diagnosing a Fortran AD boundary,
or using Lattice Tool Kit (LTK). Resolve repository paths below from the SAIGA
checkout located by SKILL.md. This file guides decisions; version pins,
commands, numerical tolerances and dated results belong in the binding and
executable example, not duplicated here.

## Start with the demonstrated boundary

Read `spec/bindings/fortran-enzyme.md`. For Wilson gauge action, also read
`spec/profiles/wilson-gauge-serial-v0.md` and
`examples/ltk-fortran-enzyme/README.md`, then inspect the bridge and tests.

Separate three milestones: compiling/running the original application,
differentiating a small scalar/complex example, and differentiating the actual
application call graph. A successful toy does not establish derived-type or
application support. Return to the original numerical entry point before
claiming integration. A thin scalar-loss wrapper is appropriate; replacing
the original calculation with the independent reference is not evidence that
the original code differentiates.

The recorded LTK experiment calls original `meas1` through `gauge_action`,
including serial periodic wing updates. Enzyme generates the local and halo
derivatives. SAIGA contributes contracts and independent validation here;
there is no Fortran SAIGA MPI runtime or handwritten gauge-force rule in this
path. Explain this division when asked what SAIGA adds.

## Visibility, ABI and state

- Ensure the selected backend sees the numerical bodies. The LTK fixture
  combines compatible Flang LLVM bitcode before the Enzyme pass. A successful
  gfortran build or a callable native library alone does not establish AD
  visibility. Inspect actual opaque calls and compiler runtime helpers.
- Keep module files and native interfaces consistent with the chosen
  toolchain. Record kinds, array lower bounds, extents, record layout, hidden
  arguments and contiguity. `SEQUENCE` does not imply `bind(C)` interoperability.
  Do not infer C/Julia ABI compatibility from a same-compiler Fortran test.
- Explicit-shape record-array success does not establish assumed-shape,
  allocatable/pointer-component or polymorphic support. Noncontiguous arguments
  can introduce temporaries and copy-back; check primal/shadow index maps and
  alias lifetimes before claiming a borrowed view.
- `intent(in/out/inout)` is not an activity, ownership or output-seed annotation.
  Classify numerical data, structural metadata and workspaces by the requested
  derivative. Preserve active workspace shadows even when the workspace is
  not a requested input.
- Prefer an existing explicit-argument entry when it captures the requested
  calculation. If COMMON, SAVE or module state participates, account for its
  active storage, shadows, mutation and cross-call lifetime. Choosing LTK's
  explicit `meas1` path does not certify differentiation of the HMC global state.

## Diagnose lowering without changing the derivative

Preserve the raw failure and exact toolchain settings before applying a
workaround. The recorded LTK pipeline fails on integer `1 - parity` without
additional type information. Its successful `annotate_types.py` supplies
truthful internal Enzyme type metadata for an audited, pinned lowering; it
does not change numerical instructions, input activity or mathematical rules.

Do not copy this into a generic "integers are inactive" pass: LLVM integer
storage can carry floating-point bits. Reuse the bridge only inside its
source/compiler/call-graph restrictions. For another application or compiler,
inspect the representation anew, preserve the requested activity, and reject
unsupported reinterpretations or opaque operations. Do not loosen checks
merely to obtain a successful compilation. Frontend-provided type information
is preferable when available and verified.

Keep compiler remedies in the binding, separate from language-neutral SAIGA
requirements. After source/compiler changes, rerun the raw compatibility case
and numerical acceptance checks; if the raw path succeeds, test that path
fully before retiring the bridge. Removing added metadata should recover the
original numerical IR for a metadata-only claim. Retain rejection checks for
the unsafe lowerings the bridge explicitly excludes.

## Shadows, halos and gauge validation

A mixed Fortran record's AD shadow is not automatically a usable application
field: numerical cotangents and structural metadata have different roles.
If future communication needs a field-like view, borrow valid primal metadata
and alias the actual shadow numerical storage under I-SHADOW; avoid copying or
accumulating the same gradient twice.

For a fresh scalar gradient, initialize numerical shadows to zero. For
accumulation, preserve completed owned baselines and initialize output-ghost
seeds according to the requested objective. Nonzero ghost shadows are seeds
for output uses, not arbitrary baselines that survive an overwrite. Test
poisoned input ghosts, zero old-ghost sensitivity, unchanged owned primal data,
and repeated reverse calls with nonzero owned baselines.

Keep intended halo routing, its independently specified adjoint, and full
action finite differences as separate checks. Include periodic seams and all
corners the application consumes or claims valid. Use an independent primal
reference and a step sweep where useful; do not rely only on a matching
forward/reverse pair or the application's existing analytic force.

For a real loss on complex links, specify the real inner product and real/imag
cotangent convention. Distinguish the ambient matrix gradient from an SU(3)
tangent derivative and from the application's HMC-force convention. Boundary
tangent checks do not certify all generator normalizations or a full HMC
trajectory derivative. Use the Wilson profile's scope when reproducing that
fixture, rather than imposing Wilson-specific tests on unrelated applications.

## Extending to MPI is a separate implementation task

Read `spec/050-communication-adjoint.md` and `spec/060-resource-lifecycle.md`.
Identify the actual application rank map, transfer stages and regions before
reusing an existing plan. LTK's MPI rank convention differs from the current
Julia Cartesian profile; later wing transfers include earlier wings. The
current Julia face-only contract is not a full corner-halo implementation.

Specify reverse stage order, owner-add semantics, overwritten destination
seeds, complex wire order, communicator/module interoperability and buffer
lifetimes. Validate the intended map, adjoint and composed objective across
the requested decompositions. Serial halo success and upstream `WithMPI`
sources are evidence to inspect, not proof of working distributed AD.
