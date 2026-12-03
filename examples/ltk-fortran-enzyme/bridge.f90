module ltk_gauge_bridge
  use field_g
  implicit none
  include '../INCLUDE/para_geometry'
contains
  ! Owned links are inputs; meas1 overwrites periodic ghost cells in u.
  ! beta is fixed in this initial profile. No local derivative is supplied.
  real(8) function gauge_action(u,beta) result(s)
    type(g_field0), intent(inout) :: u(4)
    real(8), intent(in) :: beta
    real(8) :: plaq
    call meas1(u,plaq)
    s = 6.0d0*beta*NV*(1.0d0-plaq)
  end function

  ! A separate linear objective exercises the actual local halo map and its AD.
  real(8) function halo_objective(u,w) result(s)
    type(g_field0), intent(inout) :: u(4)
    type(g_field0), intent(in) :: w(4)
    integer :: mu,i,j,x,y,z,t
    s=0.0d0
    do mu=1,4
      call set_wing_g2(u(mu))
      do t=0,NT+1
        do z=0,NZ+1
          do y=0,NY+1
            do x=0,NX+1
              do j=1,3
                do i=1,3
                  s=s+real(conjg(w(mu)%g(i,j,x,y,z,t))*u(mu)%g(i,j,x,y,z,t),8)
                end do
              end do
            end do
          end do
        end do
      end do
    end do
  end function
end module
