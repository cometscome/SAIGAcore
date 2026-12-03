! Experimental CPU complex(real64), LP64 GEMM binding.
module saiga_complex_blas
  use iso_c_binding, only: c_int,c_double_complex
  implicit none
  private
  public :: zgemm
  interface
    subroutine saiga_complex_product(meta,alpha,a,b,beta,c) bind(C)
      import c_int,c_double_complex
      integer(c_int), intent(in) :: meta(8)
      complex(c_double_complex), intent(in) :: alpha,a(*),b(*),beta
      complex(c_double_complex), intent(inout) :: c(*)
    end subroutine
  end interface
contains
  subroutine zgemm(ta,tb,m,n,k,alpha,a,lda,b,ldb,beta,c,ldc)
    character, intent(in) :: ta,tb
    integer(c_int), intent(in) :: m,n,k,lda,ldb,ldc
    complex(c_double_complex), intent(in) :: alpha,a(lda,*),b(ldb,*),beta
    complex(c_double_complex), intent(inout) :: c(ldc,*)
    integer(c_int) :: meta(8)
    meta=[iachar(ta),iachar(tb),m,n,k,lda,ldb,ldc]
    call saiga_complex_product(meta,alpha,a,b,beta,c)
  end subroutine
end module
