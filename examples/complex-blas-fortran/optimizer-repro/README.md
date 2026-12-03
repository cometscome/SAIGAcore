# LLVM 21.1.8 GVN crash: cause and bounded workaround

Investigated 2026-12-03. The initial `-O0` fallback is no longer needed.
The fixture passes at `-O2 -mllvm -enable-gvn-memdep=false`.

## Root cause

1. The Enzyme-generated IR passes `opt -passes=verify`.
2. Running `opt -passes='default<O2>' -verify-each` catches the first invalid
   transformation immediately after **GVN**, before the later ADCE crash:
   `Referring to an instruction in another function!`.
3. The affected loads carry `!invariant.group` metadata. After global argument
   specialization/unrolling, their pointers are constant GEP expressions into
   a shared global array.
4. LLVM 21.1.8's `MemoryDependenceResults::getInvariantGroupPointerDependency`
   avoids scanning users of `GlobalValue`, but a constant GEP is a
   `ConstantExpr`, not a `GlobalValue`. The scan can therefore reach loads in
   another function. A function-local dominator tree is queried for foreign
   instructions, producing an invalid dependency and a cross-function operand.
5. The attached 20-line IR reproduces the bug with only two functions and an
   array. It has no Enzyme calls, complex numbers, Fortran runtime or BLAS.
   Unlike a mechanically reduced null-pointer case, it uses valid global
   storage and contains no intentional null dereference.

This matches the upstream fix
[11f5331 / LLVM #223456](https://github.com/llvm/llvm-project/commit/11f533111575e9ccefea35a7090592375e24543b),
merged 2026-10-05. It changes the guard from `isa<GlobalValue>` to
`isa<Constant>`. This fix is present in the inspected main source, but absent
from the installed 21.1.8 source. No particular released upgrade is claimed
validated here. The BLAS reverse formulas are not the cause of this crash.

## Reproduce without Enzyme or BLAS

With LLVM 21.1.8, from this directory:

```sh
opt -passes=verify -disable-output minimal.ll
opt -passes='function(gvn)' -verify-each -disable-output minimal.ll
opt -passes='function(gvn)' -enable-gvn-memdep=false -verify-each -disable-output minimal.ll
```

The first and third commands succeed; the second fails with the cross-function
reference diagnostic. `check.py` runs these checks and validates the expected
failure signature. Set `SAIGA_FORTRAN_TOOLS` to select the installed toolchain.

## Correction and evidence

The proper compiler repair is to use a compatible LLVM build containing the
upstream fix, or backport it and rebuild LLVM/Flang and the matching Enzyme
plugin. The shared toolchain has not been modified in this investigation.

The example's build uses the narrower available workaround:

```
clang -O2 -mllvm -enable-gvn-memdep=false -c ad.bc -o ad.o
```

This keeps the O2 pipeline while disabling GVN's affected memory-dependence
analysis. It is not equivalent to stock O2 and may lose some redundant-load
optimizations; no speedup is claimed. A separate full `default<O2>` opt run
with this flag and `-verify-each` also passes. The mathematical application,
custom derivatives, input activity and generated input bitcode are unchanged.

All 27 complex GEMM composition cases and 756 finite-difference coordinates
pass with the optimized binary, including partial activity, accumulation and
saved-input tests. Maximum FD error remains `5.152360760263264e-10`.
Removing only `!invariant.group` attachments in a separate diagnostic copy also
allows O2 and the numerical suite to pass; this was a cause-isolation check,
not a transformation included in the final build.

The zero-overwrite/memset type-inference failure is a separate Enzyme issue and
remains documented. This investigation does not claim to fix it.
