# SAIGAcore

<p align="center"><img src="docs/assets/saiga_logo.png" alt="SAIGA logo" width="240"></p>

SAIGA (Scalable Automatic In-place Gradient Architecture) provides contracts,
reference implementations, conformance tests, and a development skill for
in-place distributed automatic differentiation.

An application keeps its own types and numerical formulas. A local AD backend
differentiates those formulas; SAIGA defines ownership, communication adjoints,
mutation semantics, output seeds, and resource lifetimes. This repository
contains reusable infrastructure and synthetic examples. Application-specific
adapters and external application source are not required.

## Tested applications

We used the SAIGA development skill with OpenAI’s **ChatGPT 6 Astra high**
to integrate automatic differentiation into three existing simulation codes.

| Application | Execution | What we checked |
|---|---|---|
| TeNeS | C++, MPI | We differentiated the energy with respect to the complex site tensors, including the response of the surrounding tensor network. The gradient agreed with directional finite differences when we reconverged the environment at each perturbation. |
| Bridge++ | C++, MPI | We ran hybrid Monte Carlo (HMC) with the force for a modified fermion action. The force agreed with finite differences of that action and was consistent across MPI decompositions on one, two, and four ranks. |
| Lattice Tool Kit (LTK) | Fortran, serial | We differentiated the pseudofermion action with respect to the clover coefficient at fixed gauge and pseudofermion fields. At zero coefficient, the slope was nonzero and agreed with a central difference. |

In a separate serial LTK run, we used the same skill with Anthropic’s
**Claude Opus 5.5**. Here we held the clover coefficient fixed at 1.5612
and varied the gauge links. We checked both the gauge and fermion forces
used in HMC against finite differences, repeating the fermion solve at
each perturbed gauge field.

## Start here

- [Capability and validation map](docs/capabilities.md): implemented components,
  their limits, proposed profiles, and the checks for each path.

- [Collected skill topics](docs/skill-topics.md): reusable lessons across
  language bindings, ownership, solver boundaries, memory and MPI timing.

- [Development skill](skills/saiga-development/SKILL.md): implementing or reviewing
  an integration using the contracts and executable tests.
- [Specification index](spec/000-overview.md): language-neutral requirements and
  the distinction between implemented subsets and proposed profiles.
- [Architecture](docs/implementation-architecture.md): package layers and APIs.
- [Example map](examples/README.md): ordinary functions, custom fields, and the
  optional explicit Region Program.
- [Julia / Enzyme binding](spec/bindings/julia-enzyme.md): concrete backend settings.
- [Fortran contracts](spec/bindings/fortran.md): kinds, arrays, hidden state,
  aliases, ABI and validation for different Fortran applications.
- [Fortran / Enzyme guidance](spec/bindings/fortran-enzyme.md): backend-specific
  visibility, type information and scoped compiler adaptations.
- [Inverse-quadratic actions](spec/profiles/inverse-quadratic-action-v0.md):
  an implicit first-order boundary, with fermion actions and active operator
  coefficients as application-independent examples.
- [C++ / Enzyme tensor binding](spec/bindings/cpp-enzyme.md): requirements for native
  distributed operations, backend ABI checks and independent validation.
- [Complex product/QR/SVD companion](implementations/complex-linalg/README.md):
  optional shared complex128 JVP/VJP kernels and tested C++, Julia and Fortran
  Enzyme forward/reverse bindings, including a matrix-free operator fixture.
- [MPI complex linear algebra](implementations/mpi-complex-linalg/README.md): opt-in
  distributed complex product/QR/SVD and first-order Enzyme rules in C++/Julia/Fortran.
- [Complex BLAS companion](implementations/julia-complex-blas/README.md): optional
  generic complex GEMM and dotc reverse rules.

## Install the skill

Clone this repository into the workspace where SAIGA work will be performed.
Copy `skills/saiga-development` into your Codex skills directory, for example
`~/.codex/skills/saiga-development`, preserving any local modifications first.
Then invoke `$saiga-development` and identify this checkout as the SAIGA project.
Copy the complete skill folder, including `references/` for conditional
Fortran / Enzyme and distributed dense-tensor guidance. The skill locates specifications and tests in that
checkout; installing the skill does not install implementations or their
dependencies.

The skill is maintained in English and instructs the assistant to answer in
the user's language. It does not grant permission to publish, communicate, or
modify unrelated resources. It distinguishes new backend rules from existing
application derivative implementations and requires independent validation.

### Example: run Bridge++ HMC with an automatically differentiated force

After installing the skill, open a coding-agent session in a workspace with
the SAIGAcore checkout. In our Bridge++ 2.1.3 run, we asked the agent to
choose a change to the fermion action itself. This gave us a way to tell
whether the force in hybrid Monte Carlo (HMC) included the new term.
Here are the four requests in order, translated from Japanese:

1. I would like to try integrating SAIGA into Bridge++ to enable automatic differentiation, so first I would like to download Bridge++ and check whether it can be compiled.
2. Next, I would like to be able to run HMC with forces computed using automatic differentiation, so let us consider which HMC setup would be suitable. It would be better to include fermions.
3. Also, to check that it really is using automatic differentiation, it seems useful to implement automatic differentiation for a feature that is not already included, or for an action with a small modification. Find a setup that would be suitable for that purpose.
4. OK. Then use the SAIGA skills to implement automatic differentiation in Bridge++, and carry the work through until HMC runs with forces computed using automatic differentiation.

<details>
<summary>Original Japanese prompts</summary>

1. Bridge++にSAIGAを入れて自動微分化をやってみたいので、まず、Bridge++をダウンロードしてきてコンパイルできるか確かめたいです。
2. 次に、HMCを自動微分による力で計算できるようにしたいので、どのHMCが良いか考えます。フェルミオンはあったほうがいいですね。
3. あと、本当に自動微分で実行しているか確認する、みたいな意図だと、入っていない機能とか些細な変更をした作用に対して自動微分を組むと良さそうですが、そのような意図で良さそうなセットアップを探して。
4. OK。では、SAIGAのスキルを使って、Bridge++に自動微分を実装し、HMCが自動微分による力で動くまでやってください

</details>

The agent added a plaquette-dependent term to the Wilson fermion operator
and ran MPI-parallel HMC using the resulting force. To check the new force,
we held the pseudofermion field fixed, perturbed the gauge links, and solved
again at each displacement. The force agreed with the finite difference of
the modified action. On the same configuration, the original Wilson force
with the same solved vector missed the contribution from the added term.

[Bridge++ source releases](https://bridge.kek.jp/Lattice-code/source.html) ·
[SAIGA solver and force checks](spec/profiles/inverse-quadratic-action-v0.md)

## Run the generic validation

The supplied validation environment pins Julia-compatible dependencies and
uses local package paths. Julia 1.12 is required for the complex BLAS companion;
the core package itself supports Julia 1.11 and later.

From the repository root:

```sh
julia --startup-file=no --project=validation -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl
julia --startup-file=no --threads=1 --project=validation validation/runtests.jl --mpi
```

The first test command covers logical-rank conformance, opaque numerical
functions, and complex BLAS. `--mpi` additionally launches the distributed
primitive cases and optional staged examples on 1, 2 and 4 MPI ranks. It needs
an environment that permits local MPI process communication. Compiling Enzyme
for each example can take several minutes.

`validation/LocalPreferences.toml` disables Enzyme's bitcode BLAS substitution
in this validation environment. The complex tests therefore exercise the
external-call rules without relying on that substitution. The companion does
not change a user's global preferences. See [validation notes](validation/README.md)
for results and limits.

## Repository contents

| Path | Purpose |
|---|---|
| `skills/saiga-development` | Development and review workflow |
| `spec` | Boundaries, ownership, communication, lifetime and integration contracts |
| `implementations/julia` | SAIGA Core, MPI extensions and Enzyme communication rules |
| `implementations/julia-complex-blas` | Optional local complex BLAS rules and tests |
| `implementations/complex-linalg` | Shared serial complex product/QR/SVD kernels and C++ AD tests |
| `implementations/julia-complex-linalg`, `implementations/fortran-complex-linalg` | Language bindings and serial AD tests |
| `implementations/mpi-complex-linalg` | Optional block-cyclic complex MPI operations and AD tests |
| `profiles` | Cartesian implementation and proposed tensor-network profile |
| `adapters/reference-layouts` | Synthetic storage adapters for conformance |
| `kernel-kit/halo-stencil` | Independent mathematical oracle |
| `conformance` | Single-process reference tests |
| `examples` | Generic examples independent of external applications |
| `validation` | Pinned combined environment and test launcher |

## Scope

The Julia SAIGA runtime implements blocking CPU communication with width-one
periodic faces and scalar all-reduce, including overwrite/add destinations,
input-gradient accumulation and explicit logical output seeds. Its optional
Julia complex BLAS companion supplies local first-order, width-one reverse for
real-valued losses with fixed GEMM coefficients.

Separate opt-in companions implement serial and block-cyclic MPI complex128
products, Q-only thin QR, and thin SVD with first-order forward/reverse bindings
for C++, Julia and Fortran. Their rank, gap, gauge, layout and activity restrictions
are part of the contract; they do not extend the Julia halo driver's public API.
The MPI companion also implements physical conjugate transpose and scalar sum.
It rejects empty local matrices and replicates square factor cores, so these
correctness tests do not establish scalable memory or production performance.

The explicit Region Program is optional; ordinary numerical functions do not
need an application-wide handwritten pullback or new IR. General tensor redistribution,
GPU backends, arbitrary aliases, higher derivatives, general cache validity
and asynchronous failure recovery are not established by the current tests.
Numerical conformance is evidence for tested conditions, not a formal proof.

Use the [capability map](docs/capabilities.md) to select a component and its
validation commands. The Julia validation launcher does not run the separate
native complex-factorization companions. For a release candidate, run
`python3 validation/check_distribution.py` in the clean publication checkout;
the [publication procedure](validation/README.md#distribution-check) explains
the reviewed file manifest and preservation of unrelated local work.

## License and generated code

SAIGA's original code, specifications, documentation, examples, and development
skill are licensed under the [MIT License](LICENSE), except where a separate
license or notice states otherwise. Third-party material and dependencies retain
their own licenses.

Using the SAIGA skill does not, by itself, require generated code to be licensed
under MIT or to carry a SAIGA notice. The applicable terms depend on what the
output contains and incorporates:

- **New implementations guided by the skill:** choose a license appropriate to
  your project, subject to any applicable third-party terms.
- **Copied or adapted SAIGA code or templates:** retain the MIT copyright and
  permission notice in copies or substantial portions, including when they are
  incorporated into generated code. MIT permits inclusion in projects with
  other licenses, including proprietary projects, subject to its terms.
- **Target-application or other third-party code:** preserve its license and
  attribution requirements. Automatic differentiation, source transformation,
  or AI-assisted generation does not remove those requirements. Distribution
  of a combined program must also comply with applicable dependency licenses.

These statements explain the scope of SAIGA's license; they do not relicense
third-party material or grant rights that SAIGA's contributors do not hold.

The skill folder includes its own [copy of the MIT License](skills/saiga-development/LICENSE).
Keep it when copying or redistributing the skill independently of this repository.

