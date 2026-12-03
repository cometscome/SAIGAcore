! Optional, package-independent compact column-major complex128 boundaries.
! Link complex-linalg/src/enzyme_rules.c bitcode BEFORE the Enzyme pass.
module saiga_complex_linalg
  use iso_c_binding
  implicit none
  private
  public :: saiga_zmatmul, saiga_zqr_q, saiga_zsvd
  interface
    subroutine saiga_zmatmul(m,n,k,a,b,c) bind(C)
      import c_int,c_double_complex
      integer(c_int),value::m,n,k
      complex(c_double_complex),intent(in)::a(*),b(*)
      complex(c_double_complex),intent(out)::c(*)
    end subroutine
    subroutine saiga_zqr_q(m,n,a,q) bind(C)
      import c_int,c_double_complex
      integer(c_int),value::m,n
      complex(c_double_complex),intent(in)::a(*)
      complex(c_double_complex),intent(out)::q(*)
    end subroutine
    subroutine saiga_zsvd(m,n,a,u,s,vh) bind(C)
      import c_int,c_double_complex,c_double
      integer(c_int),value::m,n
      complex(c_double_complex),intent(in)::a(*)
      complex(c_double_complex),intent(out)::u(*),vh(*)
      real(c_double),intent(out)::s(*)
    end subroutine
  end interface
end module
