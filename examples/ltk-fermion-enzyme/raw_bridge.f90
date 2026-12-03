module ltk_fermion_bridge
 use field_f
 use fpara
 implicit none
 include '../INCLUDE/para_geometry'
contains
 subroutine initialize_parameters()
  hop=0.08d0; r=1d0; Csw=0d0; cmu=(0d0,0d0)
  hopp=hop; hopm=hop; BC=[1d0,1d0,1d0,-1d0]
  eps=1d-26; imax=2000
  call mk_gamma
 end subroutine
 subroutine set_config(u)
  type(g_field0),intent(in)::u(4)
  type(g_field0)::ug(4)
  common /config/ ug
  integer mu
  do mu=1,4
   ug(mu)%g=u(mu)%g
   ug(mu)%parity=u(mu)%parity
   ug(mu)%direction=u(mu)%direction
   call set_wing_g2(ug(mu))
  enddo
 end subroutine
 real(8) function bilinear(u,eta,chi,seed) result(value)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::eta,chi
  real(8),intent(in)::seed
  type(f_field)::x,y
  call set_config(u)
  Csw=0d0
  x%f=chi%f
  call wxvect(y,x,2)
  value=-2d0*seed*real(eta*y,8)
 end function
end module
