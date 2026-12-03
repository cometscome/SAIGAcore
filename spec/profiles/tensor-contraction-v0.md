# Fixed dense tensor-network contraction profile

Status: bounded experimental profile; not general tensor redistribution or SVD.

## Mathematical fixture

Three tensors define an open-boundary three-site matrix product state:

```
A: (4, 2), B: (2, 2, 3), C: (3, 3)
W[i,j,r]   = sum_l A[i,l] B[l,j,r]
Psi[i,j,k] = sum_r W[i,j,r] C[r,k]
J = beta / 2 * sum_(i,j,k) Psi[i,j,k]^2
```

All entries are real. One-based, column-major fixture entries are
`A[n]=sin(n)`, `B[n]=cos(n)`, `C[n]=sin(n/3)`; `beta=0.73`.
This specifies values, not a language-specific memory-layout requirement.
Bond dimensions, contraction order and index maps remain fixed through reverse.
The example materializes the small wavefunction; it is not an efficient
large-MPS norm algorithm or a test of truncation/optimization sweeps.

## Contracts

- **T-OWNERSHIP:** Partition physical index `i` into contiguous equal blocks
  over 1, 2 or 4 ranks in the prepared communicator. `A` follows this partition;
  `B`, `C` and `beta` are replicas of single logical inputs. Local workspaces
  hold only the local `i` block. Rank permutations of the parent communicator
  do not alter the global mathematical input.
- **T-OUTPUT:** A scalar all-reduce sums local losses. Its physical outputs
  represent one logical objective. The output boundary seeds one copy; input
  replicas accumulate only newly generated contributions. This reuses `010`
  and `050`; it introduces no tensor-specific collective rule.
- **T-OVERWRITE:** Both contractions overwrite their destination. Reverse
  propagates to the inputs but has zero sensitivity to old workspace contents.
  Caller-provided input cotangents are accumulated into, not reset. Repeat
  execution must preserve the already assembled baseline exactly once.
- **T-ACTIVITY:** Request all inputs or each of the four inputs separately.
  Unrequested inputs remain constants; intermediate workspaces still carry
  cotangents. A backend that cannot execute a selection does not conform for
  that selection. Runtime activity detection is not required by this profile.
- **T-LOCAL-AD:** Contractions use the selected package's primal implementation.
  No application-level derivative formula replaces the network. Record backend
  selection and any source changes; a slower fallback is not proof that the
  optimized backend works.
- **T-ORACLE:** Compare all input entries and beta to a serial scalar-loop
  reference, with central difference step `1e-6`, absolute tolerance `2e-8`
  and relative tolerance `2e-7`. Compare primal at absolute tolerance `1e-12`.

## Boundary of the claim

Only the scalar loss is communicated here; the tensor index contracted between
sites is local. This tests the combination of local tensor AD, partitioned
inputs, replicated inputs and overwritten workspaces. It does **not** test a
tensor crossing a rank boundary, a bond distributed over ranks, redistribution,
block-sparse sectors, complex numbers, SVD, GPU or dynamic contraction plans.

A redistribution profile must additionally define source/destination ownership,
the exact index map, overwrite/add behavior, its adjoint under the chosen inner
product, buffer lifetimes and independent labelled-transfer tests. Do not force
this into a Cartesian halo interface or declare it implemented from this test.

## Implementation status

This document defines a reusable acceptance fixture. A package-specific
contraction integration is not included in this generic repository. Implement
and validate the stated map and all input selections before claiming this
profile. Local contraction plus scalar reduction does not establish tensor
redistribution, factorization or GPU support.
