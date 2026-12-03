# Geometry and tensor profiles

SAIGA Core owns differentiable boundaries, ownership, mutation, communication
adjoints, logical outputs and resource lifetimes. A profile supplies the map
being transferred and the storage capabilities needed by that map.

The Cartesian profile uses owned extents, component shapes and periodic face
neighbors. Its width-one face contract excludes corners; a completed face
exchange cannot certify a whole application cache or halo. Field adapters may
keep arbitrary supported component layouts while agreeing on wire order.

A tensor profile instead needs index identity, orientation, extent and sector
meaning, together with contraction and redistribution ownership. A local
contraction followed by a scalar reduction requires no Cartesian halo adapter.
The [fixed contraction fixture](../spec/profiles/tensor-contraction-v0.md) defines
a candidate acceptance contract; it is not an implemented external package
integration. The [tensor-network profile](../profiles/tensor-network/README.md)
keeps redistribution and factorization policies explicitly proposed.

Shared evidence obligations are labelled destination mapping, the adjoint law
under the selected inner product, and a complete composed finite-difference
comparison. Two matching wrong maps can pass an adjoint test, so it cannot
replace labelled routing or an independent reference.

Applications retain their numerical methods. Inspect primal call boundaries
before writing backend rules, preserve requested activity and input baselines,
and keep application-specific layout or constructor assumptions out of Core.
