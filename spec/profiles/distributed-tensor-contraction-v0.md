# Distributed dense tensor contraction: proposed conformance profile

Status: language-independent proposed requirements. This document does not
supply a distributed tensor runtime, a package-specific fixture or a generic
C++ frontend. See the [C++ guidance](../bindings/cpp-enzyme.md) for native
backend/ABI obligations. The separate [local contraction profile](tensor-contraction-v0.md)
does not establish physical redistribution.

## Mathematical scope

Declare logical tensor indices, extents, contraction pairs, input/output
permutations, storage layout and ownership in the actual communicator. A
representative real-valued map is

```
C[a,b,c,d] = sum_(i,j) A[i,a,j,b] B[c,j,d,i]
O[c,a,d,b] = C[a,b,c,d]
L = beta/2 * sum_(a,b,c,d) (C[a,b,c,d] - T[a,b,c,d])^2
```

A binding chooses and records its dimensions and deterministic input/target
values. Use a nonuniform target and nonidentity input/output maps so that a
permutation-invariant scalar norm cannot hide incorrect routing. State which
inputs are partitioned or replicated and which coefficients are active. A zero
coefficient does not make its requested derivative inactive.

Logical permutations can be metadata-only or require physical movement. Trace
the executed operations instead of inferring communication from the source
notation. For block-cyclic distributions, select test dimensions crossing block
boundaries and establish actual cross-rank traffic.

## Required semantics

| ID | Requirement |
|---|---|
| DT-MAP | Establish each logical source/destination and local slot independently of rank labels and equal buffer sizes. |
| DT-REDISTRIBUTE | Apply the transpose of the actual packed route. Consume overwritten destination cotangents and add contributions to owners. A nonbijective route needs sums, not an assumed inverse permutation. |
| DT-PRODUCT | Differentiate the declared matrix/tensor product under its real/complex pairing and operand mutation semantics; an opaque backend requires a justified primitive rule. |
| DT-ACTIVITY | Preserve requested partial activity and constant primals; reject active aliases before interpreting backend-specific shadow sentinels. |
| DT-SEED | Separate a single logical final seed from primitive collective pullbacks, including intermediate non-root uses. |
| DT-BASELINE | Accumulate new gradients; reduce only new replicated contributions, then add completed baselines once. |
| DT-TAPE | Save or reconstruct nonlinear operands independently of reused primal scratch; retain layout and borrowed resources through reverse. |
| DT-COMPOSE | Compare the original primal, adapted primal and complete derivative against independent numerical references. |
| DT-REJECT | Declare unsupported extents, aliases, layouts and activity schedules; reject before numerical mutation where guaranteed. |

For packed Alltoallv, retain source packing positions, destination receive
positions, per-peer counts and displacements. Reverse packs in forward receive
order, exchanges with reversed count/displacement roles, and adds through source
positions. Validate count widths and destination coverage before payload traffic.
Zero peer counts and empty-rank support must be specified separately.

## Acceptance obligations

Use three distinct checks: labelled intended routing, adjoint identities, and
complete composition. A matching but wrong forward/reverse pair can pass the
second check. A norm can conceal a wrong permutation in the third; compare
individual outputs and use nonuniform data.

Compare every small-fixture gradient with an independent oracle and fresh-primal
finite differences. Exercise individual and joint active inputs, nonunit seeds,
nonzero baselines, repeated calls and zero coefficients. Reject nonfinite values
before computing a max-based error; NaN must not silently turn into success.

Exercise non-root seeds in reordered communicators, intermediate allreduce uses
on different ranks, and multiple process grids. Mutate operands and reuse scratch
before reverse. Check the supported live-tape, close and alias rejection cases.
Record tested shapes, tolerances, backend versions and actual remote movement.
No numeric tolerance or passing result is asserted by this proposed profile.

## Claim boundaries

A prepared composition is not evidence that arbitrary application objects can be
differentiated directly. Native distributed BLAS is not proof of zero-copy,
allocation-free or scalable execution. Measure saved operands, packing buffers,
workspace and complete computation separately when making those claims.

Complex pairings, weighted/nonbijective redistribution, empty ranks, arbitrary
shapes, general aliases, SVD/QR, truncation, higher derivatives, accelerators and
asynchronous transport require distinct stated contracts and evidence.
