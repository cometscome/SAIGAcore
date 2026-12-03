# Generic distribution consolidation, 2026-12-03

This update collects reusable guidance for native distributed tensor operations,
Fortran and C++ backend boundaries, inverse quadratic actions, communication
adjoints, saved values, memory accounting and MPI timing. Application-specific
source, measurements, audits and reports are excluded from the current tree.
No repository history rewriting is performed.

The mathematical and backend obligations are separated from implementation
claims. The distributed tensor profile and native C++ guidance are proposed
acceptance requirements, not an included tensor runtime. Existing generic Julia
implementations are unchanged.

## Checks performed for this update

- Development skill structure validated; all relative Markdown file targets
  resolved within the publication checkout.
- Publication paths and text checked for excluded application identifiers.
- Shell syntax checked for retained scripts. Toolchain setup was relocated,
  not reinstalled; its lockfile and setup remain independent of application code.
- Synthetic inverse quadratic fixture rebuilt and executed: native primal CG,
  true residuals, bilinear and complete-action differences, saved-input checks,
  repeated accumulation, inadequate-solve rejection and tolerance sweep passed.
  Tight true relative residual: 1.93e-16. Numerical arithmetic unchanged.
- Synthetic Fortran complex BLAS fixture rebuilt and executed in an isolated
  copy: 27 primal/activity/accumulation/saved-input cases and 756 real/imaginary
  finite-difference coordinates passed. Maximum primal error 6.67e-16;
  maximum finite-difference error 5.16e-10. Existing native BLAS rule and bounded
  raw-backend diagnostic retained.

These two numerical checks used the existing pinned Flang/LLVM 21.1.8 and
Enzyme revision `6d31bfedec0202322bb29e7f3130817680bac66c` toolchain. They do not
validate a distributed C++ implementation, every optional backend or a new
Julia runtime version. The unchanged generic Julia suite was not rerun for
this documentation/publication update. Earlier dated evidence retains its own
scope and is not relabeled as new validation.
