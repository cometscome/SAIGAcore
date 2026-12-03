# Distributed State and Ownership

Status: exploratory v0.0

## State classes

Describe ownership and physical copies at each operation boundary, in the
actual communicator:

- `owned`: exactly one rank owns the mathematical degree of freedom;
- `ghost`: a cached copy populated by communication;
- `replicated`: participating ranks hold copies of one logical value.

Record how a value was produced separately. `reduced` describes a reduction
result, not an alternative ownership class: a SUM allreduce produces a reduced,
replicated result; a SUM reduce produces a reduced result owned by its root.
Independent rank-local inputs are not replicas merely because their numerical
values happen to agree. State the communicator or subgroup over which a value
is replicated, as well as any partitioning across groups.

Ownership, production history, AD activity and final output seeds are separate
parts of the differentiable kernel boundary. Memory location alone is
insufficient to infer them. See `010` and `050` for gradient assembly and the
adjoints of intermediate collective uses.

## Forward halo rule

For a periodic nearest-neighbor decomposition, rank `r` receives:

```text
left_halo[r]  = owned[previous_rank(r)].last
right_halo[r] = owned[next_rank(r)].first
```

For overwrite halos, old halo contents do not affect the updated halo and
are not independent physical inputs. Their shadows still carry intermediate
derivatives. Accumulate halos additionally depend on the incoming ghost state;
that dependence must not be silently removed. See `050` for both maps.

## Gradient ownership

The final gradient of a distributed state is defined on owned values. A ghost
cotangent is an intermediate contribution and must be accumulated into the
shadow of its owner before the reverse kernel boundary completes.

For overwrite, the consumed ghost cotangent is cleared as part of the
mathematical pullback, not merely as a debug aid. For accumulate, it is retained
because the old ghost contributes through an identity map. See `050`.
