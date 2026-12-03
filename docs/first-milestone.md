# First conformance milestone

The initial `halo-stencil-v0` oracle demonstrates a periodic one-dimensional
stencil split into logical ranks, forward halo copies, local differentiation,
reverse accumulation from ghosts to owners, and agreement with finite differences.

The [kernel reference](../kernel-kit/halo-stencil/README.md) gives the independent
mathematical example. `conformance/cases/halo-stencil` and
`conformance/cases/adapter-independence` test its behavior with different storage
layouts. Region Program and Cartesian descriptor tests cover their distinct
contracts. These logical-rank tests do not stand in for real MPI execution.

The generic distributed-primitives suite extends this to 1/2/4 MPI ranks,
ordinary functions, custom fields, component layouts, partial activity,
output seeds, mutation and resource checks. Run it through the
[validation environment](../validation/README.md) and report actual versions
and outcomes. A future profile must define and test its own map before claiming
support from a shared interface.
