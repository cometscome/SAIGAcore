# LTK gauge action with Fortran / Enzyme

This optional experiment differentiates the **existing Lattice Tool Kit**
`meas1` call path, including its serial periodic wing updates. The numerical
source and application record layouts are unchanged. A thin Fortran bridge
returns `S=6*beta*V*(1-plaq)` with fixed `beta=1.9`.

The resulting native executable uses Enzyme-generated reverse code, not a
handwritten gauge force or Julia rewrite. There is no Julia, SAIGA MPI runtime,
or handwritten local/halo derivative in this execution. It exercises the
ordinary-function, mixed-storage, mutation and adjoint contracts as a first
Fortran binding experiment.

See the [Fortran binding](../../spec/bindings/fortran-enzyme.md) and the
[serial Wilson profile](../../spec/profiles/wilson-gauge-serial-v0.md). This
example is optional and is not part of the generic Julia validation launcher.

## Reproduction

Tested on Linux x86_64 with Flang/LLVM 21.1.8 and Enzyme commit
`6d31bfedec0202322bb29e7f3130817680bac66c`. The toolchain script installs into
`/tmp/saiga-fortran-tools` by default, using the recorded conda-forge explicit
package list, then builds the upstream Enzyme plugin and Fortran modules.
It needs network access, Git, CMake and a C++ compiler. It changes no global
compiler configuration. The recorded build used CMake 4.0.2 and GNU C++ 11.5.0.

```sh
# From this example directory; once if the toolchain is absent:
bash toolchain/setup.sh

# Supply a clean checkout of the pinned upstream dependency. For a fresh path:
git clone https://github.com/cometscome/Lattice-Tool-Kit.git /tmp/saiga-ltk-source
git -C /tmp/saiga-ltk-source checkout --detach d1cb032f7851f73f0e9a750ed5c6d258f5d621f0
export LTK_SOURCE=/tmp/saiga-ltk-source

bash build.sh
LTK_SHAPE=2,4,2,4 LTK_BUILD="$PWD/build-2424" bash build.sh
```

In the development workspace the existing checkout is
`/tmp/saiga-ltk-feasibility`, which is the default `LTK_SOURCE`.
`SAIGA_FORTRAN_TOOLS` can override the toolchain root, for both setup and build.
`LTK_BUILD` overrides the build directory. Original source files are compared
byte-for-byte with the pinned Git commit and copied into the build directory.
Only the staged `INCLUDE/para_geometry` lattice extents change for the second
shape. The original checkout remains untouched. Provenance JSON includes both
upstream and staged hashes, compiler identity and plugin SHA-256.

The pipeline is:

```text
unchanged LTK .f files + bridge.f90 + test_ltk.f90
  -> Flang -O1 -flto, each translation unit separately
  -> llvm-link (local numerical bodies visible to Enzyme)
  -> annotate_types.py (audited load/store type metadata only)
  -> opt -load-pass-plugin=FlangEnzyme-21.so -passes=enzyme
  -> Flang -O2 / LLD -> native executable
```

`build.sh` fails on a revision/source mismatch or unsupported lowering. It does
not alter activity or silently switch to a handwritten/reference derivative.
The final link in the recorded environment uses the locked LLD package; the
Enzyme pass itself runs with LLVM 21.1.8.

## Why the type bridge is necessary

Without the metadata bridge, the native LTK path fails in `gshift1` on the
integer expression `1 - parity`. The bounded failure is reproducible with:

```sh
LTK_TEST_DRIVER=probe LTK_TYPE_HINTS=0 LTK_BUILD="$PWD/build-unannotated" bash build.sh
```

This command is expected to exit nonzero with the recorded versions. Keep the
failure visible when upgrading; if it starts passing, rerun the full numerical
fixture without the workaround before claiming native support. The diagnostic
excerpt is in [results/raw-diagnostic.txt](results/raw-diagnostic.txt).

The successful path supplies Enzyme's `enzyme_truetype` metadata for the
audited scalar i32 and double accesses in the reachable graph. This does not
reorder fields or edit LTK's numerical source. It is **not** a general inference
that LLVM integer values are non-differentiable: integer bitcasts/transfers
can encode real numbers. The source/compiler pin and restrictive lowering
checks are part of the supported slice. No assertion about arbitrary Fortran
records, descriptors or compilers follows. See F-TYPES in the binding.

The checked graph contains `gauge_action`, `halo_objective`, `meas1`,
`make_staple1`, `set_wing_g2`, `set_zero`, `tracev`, and the LTK module procedures
`gsubst1`, `gshift1`, `gadd`, `prod0`, `prod1`. The production objective is
`gauge_action`; `halo_objective` is a separate linear conformance fixture.
The [binding checks](results/binding-checks.json) also verify that stripping the
added metadata exactly recovers the original LLVM text, and that injected
integer-to-float bit reinterpretation and an unknown external runtime call are
rejected before differentiation.

## Results recorded 2026-12-03

All acceptance checks passed on both shapes. Numerical claims below refer to
the annotated pipeline, not the failing raw pipeline.

| Shape | Input | Coordinates checked | Max absolute AD–FD error |
|---|---|---:|---:|
| 4x4x4x4 | General complex near identity | 18,432 | 1.38e-8 |
| 4x4x4x4 | SU(3) links | 18,432 | 7.90e-9 |
| 2x4x2x4 | General complex near identity | 4,608 | 2.35e-9 |
| 2x4x2x4 | SU(3) links | 4,608 | 1.63e-9 |

Each coordinate is checked by a centered difference of the actual LTK scalar
action with step `1e-4`. Acceptance uses
`abs(AD-FD)/(1+abs(AD)) <= 2e-7`, with explicit non-finite checks.
The initial SU(3) links are checked for unitarity and determinant one.

The fixture also passes:

- Independent primal action from explicit modulo indices and intrinsic matrix
  multiplication, without calling LTK's products, shifts, wings or measurement.
- Labelled full 4D periodic halo routing, including corners; an independent
  transpose accumulation and real inner-product test. The max transpose error
  was below `2.1e-15` on both shapes.
- Poisoned incoming ghosts, unchanged owned primal entries and primal metadata,
  and zero sensitivity to overwritten input ghosts.
- Two reverse calls with a nonzero completed owned-gradient baseline, yielding
  exactly the intended `baseline + 2*gradient` within `2e-11` absolute tolerance.
- Whole-field directional derivatives compared with the independent action at
  steps `1e-3`, `1e-4`, `1e-5`. Scaled errors decrease from about `6e-7` to below
  `7e-11` on these fixtures.
- Two SU(3)-preserving tangent directions (diagonal and mixing generators) at a
  boundary link, compared with the independent action over the same step sweep.

The tolerance details and obligations are in the profile. Logs and provenance:
[4^4 run](results/run-4444.txt), [noncubic run](results/run-2424.txt),
[summary](results/summary.json), [4^4 provenance](results/provenance-4444.json),
[noncubic provenance](results/provenance-2424.json).

## Limits and costs

This is first-order, single-process CPU reverse mode with static input activity,
fixed geometry, explicit-shape records, `NBUSH=1`, `NDW=1`, periodic boundaries,
fixed beta and an isotropic Wilson plaquette action. There is no comparison to
LTK's existing analytic force; finite differences and an independent primal
are the oracles. The tangent tests do not certify a complete force-generator
normalization interface.

No MPI, clover/fermion/rectangle action, active beta, dynamic topology,
noncontiguous borrowed view, arbitrary alias, GPU or higher derivative is
claimed. Generated shadow metadata is not certified as a standalone application
field. The bridge avoids HMC's `COMMON /config/` by using the explicit-argument
`meas1` entry. The original LTK temporary objects and Enzyme tape can allocate;
this test makes no allocation-free, low-memory or performance claim.

LTK is fetched separately and retains its upstream license. No upstream
numerical source is vendored into this repository. `prepare_source.py` stages
the small dependency set under ignored build directories only.
