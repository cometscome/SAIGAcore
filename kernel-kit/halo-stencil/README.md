# Halo stencil reference kernel

This kernel is the first executable model of a SAIGA communication boundary.
It is deliberately small enough that the primal and adjoint can be inspected by
hand.

For `x = 1:8`, split across two logical ranks:

```text
rank 1 owned = [1, 2, 3, 4], halos = [8 | 5]
rank 2 owned = [5, 6, 7, 8], halos = [4 | 1]
```

The periodic Laplacian is:

```text
y = [-8, 0, 0, 0, 0, 0, 0, 8]
J = 1/2 dot(y, y) = 64
dJ/dx = [-24, 8, 0, 0, 0, 0, -8, 24]
```

During the local pullback, rank 1 produces a cotangent for its left halo and
rank 2 produces a cotangent for its right halo. `fold_halo_adjoint!` returns
those contributions to the owned shadows of `x[8]` and `x[1]` respectively.

`julia/reference.jl` is a mathematical oracle, not the final MPI runtime.
