# Distributed State and Ownership

Status: exploratory v0.0

## State classes

A distributed array element is classified as one of:

- `owned`: exactly one rank owns the mathematical degree of freedom;
- `ghost`: a cached copy populated by communication;
- `replicated`: every participating rank intentionally holds the same value;
- `reduced`: the value is produced by a collective reduction.

The classification is part of the differentiable kernel boundary. Memory
location alone is insufficient to infer ownership.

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
