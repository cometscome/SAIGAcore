; LLVM 21.1.8: GVN must not reuse a load belonging to another function.
; No Enzyme, Fortran, BLAS, custom rules, loops or floating-point derivatives.
@values = global [2 x double] zeroinitializer

define double @first() {
entry:
  store double 0.0, ptr @values
  %x = load double, ptr getelementptr ([2 x double], ptr @values, i64 0, i64 1), !invariant.group !0
  ret double %x
}

define double @second() {
entry:
  %y = load double, ptr getelementptr ([2 x double], ptr @values, i64 0, i64 1), !invariant.group !1
  ret double %y
}

!0 = distinct !{}
!1 = distinct !{}
