# Opaque multistage in-place MPI experiment

> This remains a focused mutation/tape experiment. Its hand-built schedule is
> evidence for the Region Program design, not the canonical public API. See the
> [redesigned example map](../README.md).

This experiment evaluates a hidden three-stage nonlinear operation:

```text
U0
 -> stage 1 overwrites owned U
 -> MPI halo epoch 1
 -> stage 2 reads halo and overwrites owned U
 -> MPI halo epoch 2
 -> stage 3 computes a root-owned global objective
```

Reverse execution is explicit and ordered:

```text
root seed broadcast
 -> Enzyme stage 3 pullback
 -> transpose of MPI halo epoch 2
 -> Enzyme stage 2 pullback
 -> transpose of MPI halo epoch 1
 -> Enzyme stage 1 pullback
```

The application module imports neither SAIGA, MPI, nor Enzyme. It exposes the
state port, each stage's footprint and mutation effect, and callable entry
points. Numerical formulas and storage fields remain module-owned.

The bridge uses a versioned tape even though the physical field is overwritten.
It saves stage 1 inputs and the three local inputs of stages 2 and 3. This is the
simple `StoreInputs` policy; checkpoint/recompute is not implemented here.

## Problems exposed by the experiment

- Stage 2 reads neighbors and overwrites the same field. A naive sequential
  in-place loop changes later inputs, so forward and reverse traversal produce
  different answers. The prototype snapshots all stage 2 inputs before writing.
- The safe tape stores eight scalar values per owned site: one stage 1 input,
  three stage 2 inputs, three stage 3 inputs, and one stage 3 output. Matrix
  payloads would make this expensive, so checkpoint/recompute is required.
- MPI tags are assigned from a fixed base in this isolated example. Multiple
  concurrent plans need a communicator duplication or a central epoch/tag
  allocator.
- Every exchange currently allocates buffers and waits immediately. Production
  code needs persistent buffers, explicit request lifetimes, and overlap of
  communication with conflict-free interior stages.
- The operator parameters are constant. Active parameters replicated across
  ranks would require a reverse reduction of their cotangents.

Run all real-MPI cases:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
```

The launcher executes one, two, and four ranks and compares the distributed
gradient with a serial centered finite difference of every global component.
