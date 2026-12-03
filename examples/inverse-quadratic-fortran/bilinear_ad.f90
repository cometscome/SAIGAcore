! Enzyme sees only this translation unit, never the CG implementation.
module bilinear_ad
  use iso_fortran_env, only: real64
  use enzyme, only: enzyme_autodiff, enzyme_dup, enzyme_const
  implicit none
  integer, parameter :: n = 6
contains
  ! Synthetic complex operator, independent of any physical Dirac implementation.
  subroutine apply_d(u,x,y)
    complex(real64), intent(in) :: u(2), x(n)
    complex(real64), intent(out) :: y(n)
    complex(real64) :: coefficient
    integer :: i,j
    y = (0.0_real64,0.0_real64)
    do j=1,n
      do i=1,n
        coefficient = cmplx(0.02_real64*sin(real(i+2*j,real64)), &
          0.03_real64*cos(real(2*i-j,real64)),real64)
        if(i==j) coefficient = coefficient + 1.0_real64+0.3_real64*i
        coefficient = coefficient + 0.04_real64*sin(real(i*j,real64))*u(1) &
          + 0.03_real64*cos(real(i+j,real64))*conjg(u(2)) &
          + 0.01_real64*sin(real(i-j,real64))*u(1)*u(2)
        y(i) = y(i) + coefficient*x(j)
      end do
    end do
  end subroutine

  real(real64) function bilinear(u,eta,chi,seed) result(value)
    complex(real64), intent(in) :: u(2), eta(n), chi(n)
    real(real64), intent(in) :: seed
    complex(real64) :: y(n)
    call apply_d(u,chi,y)
    value = -2.0_real64*seed*real(sum(conjg(eta)*y),real64)
  end function

  subroutine reverse_bilinear(u,du,eta,chi,seed)
    complex(real64), intent(in) :: u(2), eta(n), chi(n)
    complex(real64), intent(inout) :: du(2)
    real(real64), intent(in) :: seed
    call enzyme_autodiff(bilinear,enzyme_dup,u,du, &
      enzyme_const,eta,enzyme_const,chi,enzyme_const,seed)
  end subroutine
end module
