module complex_blas_application
  use iso_fortran_env, only: real64
#ifdef SAIGA_COMPLEX_BLAS
  use saiga_complex_blas, only: zgemm
#endif
  implicit none
contains
  real(real64) function loss(a,b,c,ta,tb,alpha,beta) result(y)
    complex(real64), intent(in) :: a(2,2),b(2,2),alpha,beta
    complex(real64), intent(inout) :: c(2,2)
    character, intent(in) :: ta,tb
    integer :: i,j
    call zgemm(ta,tb,2,2,2,alpha,a,2,b,2,beta,c,2)
    y=0
    do j=1,2
      do i=1,2
        y=y+real(conjg(c(i,j))*c(i,j),real64)
      end do
    end do
  end function

  real(real64) function loss_overwrite(a,b,c,ta,tb,alpha,beta) result(y)
    complex(real64), intent(inout) :: a(2,2),b(2,2),c(2,2),alpha,beta
    character, intent(in) :: ta,tb
    y=loss(a,b,c,ta,tb,alpha,beta)
    ! A later overwrite must not destroy the GEMM reverse's saved inputs.
#ifdef ZERO_OVERWRITE
    a=0; b=0; alpha=0; beta=0
#else
    a=(0.123_real64,-0.456_real64); b=(-0.789_real64,0.234_real64)
    alpha=(0.345_real64,-0.678_real64); beta=(-0.912_real64,0.567_real64)
#endif
  end function
end module
