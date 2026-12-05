# Randomized spectral response through operator callbacks

Use this guidance when differentiating a randomized factorization whose input is
an operator rather than a stored matrix. Read [spectral-response.md](spectral-response.md)
and the spectral-factor profile in the located SAIGA checkout. For implemented
complex primitive JVP/VJP boundaries across languages, also read
[complex-primitive-ad.md](complex-primitive-ad.md). This is a workflow,
not a general factorization runtime or a declaration of backend support.

## Establish the executed map

Read the callback bodies and their call sites. Write down shapes, contracted
axes, operand order and conjugations. A callback implementing left multiplication
is not necessarily an adjoint callback: the caller may supply conjugation and
permutation. Check both actions against a small explicit operator and test the
adjoint identity under the declared complex inner product. Dense construction is
a small-fixture oracle, not a requirement for the production numerical path.

Treat numerical fields captured by either callback as active when they depend
on the differentiated inputs. A read-only reference or a const method does not
make those values mathematically constant. Separate these values from integer
shape/topology metadata. Exercise each capture independently as well as jointly.

Record the actual sketch distribution, sampled values, target rank, oversampling
convention, power iterations, orthogonalization and truncation. A factor called
an oversampling factor may describe additional columns rather than total sketch
width. Replaying the actual sampled array is stronger evidence than reseeding:
layout, process decomposition or generator-consumption order can change samples.
For pathwise AD hold that sample fixed in AD and every reference evaluation.
State separately whether a derivative of an expectation is intended; one frozen
sample does not establish it. Do not freeze an active sampled range basis.

## Preserve primitives and expose the boundary

Try the original application-owned types and preserve the raw failure reproducer
if the compiler fails. When a prepared numerical-buffer boundary is needed,
retain the operator contractions and original factorization backend where
possible. Use the narrowest required primitive rules, and state exactly which
parts AD generates and which rules are supplied explicitly. Prepared composition
does not demonstrate direct AD of native objects. A serial rule does not certify
distributed factorization, reverse mode or higher derivatives.

When adding compiler type information, prove the actual memory layout and limit
annotations to audited homogeneous buffers or specific scalar accesses. Do not
tag mixed metadata/numerical objects as floating point. Verify that the bridge
changes only type information and that the numerical instructions are preserved.
Keep compiler-specific ABI repairs in the integration or language binding.

## Complex outputs and supported domain

Specify the real scalar objective and complex tangent pairing. For the convention
`g = dL/dRe(z) + i*dL/dIm(z)`, the directional derivative is
`dL = Re(sum(conj(g)*dz))`. Test real and imaginary directions explicitly.

Individual singular vectors have a phase gauge. Start with reconstructed matrices
or invariant factor products, and verify that the chosen observable is nontrivial;
an identity enforced by factor normalization can hide derivative errors. A rule
choosing its own factor gauge is insufficient for arbitrary phase-sensitive
losses or raw-vector finite differences. Such outputs require a specified gauge
and matching alignment in the reference.

Check this condition for the **complete downstream computation**, not just the
loss used to test a single factorization. A later randomized approximation with
a fixed sketch can depend on the basis selected by an earlier factorization.
Invariance of the sampling distribution does not establish invariance for one
realized sample. As a diagnostic, add a pure phase tangent
`delta_U = U i diag(alpha)`, `delta_Vh = -i diag(alpha) Vh`, `delta_s = 0`
at an intermediate SVD and propagate it through the remaining program. A
phase-invariant final scalar must have zero response, within numerical error.
Compare with a deterministic factorization path where available; keep the
diagnostic phase perturbation out of the production derivative.

If this test fails, a rule defined only for phase-invariant losses is outside
its domain even when every individual spectrum is separated and every primitive
test passes. Matching the executed backend's phase convention, or explicitly
defining and validating a different canonicalized algorithm, is then necessary.
Do not silently transport/resample sketches or canonicalize factors: these can
change the fixed-sample primal map. A full-width sketch is a useful control but
does not validate a genuinely approximate randomized path. Preserve failures as
composition evidence and reject unsupported public AD requests.

For a thin complex SVD, check the imaginary diagonal phase response as well as
off-diagonal rotations. Rectangular factors also need contributions from the
orthogonal complement. Reconstruction response to a pure phase perturbation
and generic directions on both tall and wide matrices expose different omissions.
Do not transfer a real square-matrix rule without these checks.

Establish QR rank, the spectral gaps required by the chosen factor rule, retained
rank and the domain of subsequent inverse or square-root scaling. Validate these
conditions along the perturbed path. A simple-spectrum rule can reject invariant
maps that admit a more general cluster rule; report the implementation's domain
without declaring those maps mathematically nondifferentiable. Reject unsupported
cases explicitly rather than changing ranks silently or clipping denominators.

## Independent evidence

Compare adapted primals against the original implementation at base and perturbed
inputs, using matched samples and thresholds. Add an independently expressed small
reference for axes and conjugations. Compare full invariant output tangents and a
weighted real objective with a finite-difference step sweep of original primals.
Differences through the same handwritten derivative rule are not independent.

Include zero directions, nonunit seeds, repeated calls, constant-input preservation
and separate activity of captured fields. Test deliberately omitted range-basis,
complex-phase and complement responses: agreement on an insensitive scalar alone
is weak evidence. A gradient assembled from real/imaginary coordinate JVPs is a
valid first-order check, but must be labeled as such rather than reverse AD.

Keep source identities, extracted code, failure logs, concrete layouts and numerical
results in the application integration workspace. Promote only reusable contracts
and checks, with explicit preconditions, into this skill.
