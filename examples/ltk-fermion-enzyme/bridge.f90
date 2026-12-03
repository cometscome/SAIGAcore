module ltk_fermion_bridge
 use field_f
 use fpara
 use enzyme, only: enzyme_autodiff,enzyme_dup,enzyme_const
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
 real(8) function clover_bilinear(u,work,x,y,fmat,gwork,vwork,coefficient,eta,chi,seed) result(value)
  type(g_field0),intent(in)::u(4)
  type(g_field0),intent(inout)::work(4)
  type(f_field),intent(inout)::x,y
  complex(8),intent(inout)::fmat(3,3,NV,6),vwork(3,4,NV)
  type(g_field1),intent(inout)::gwork(4)
  real(8),intent(in)::coefficient,seed
  type(f_field),intent(in)::eta,chi
  integer mu
  do mu=1,4
   work(mu)%g=u(mu)%g
   call set_wing_g2(work(mu))
  enddo
  x%f=chi%f
  call wilson_bound(work,y,x)
  call mkf_bound(work,hop,coefficient,fmat,gwork(1),gwork(2),gwork(3),gwork(4))
  call vclover_bound(y,x,fmat,vwork)
  value=-2d0*seed*real(eta*y,8)
 end function
 real(8) function bilinear(u,work,x,y,eta,chi,seed) result(value)
  type(g_field0),intent(in)::u(4)
  type(g_field0),intent(inout)::work(4)
  type(f_field),intent(inout)::x,y
  type(f_field),intent(in)::eta,chi
  real(8),intent(in)::seed
  complex(8)::fmat(3,3,NV,6),vwork(3,4,NV)
  type(g_field1)::gwork(4)
  value=clover_bilinear(u,work,x,y,fmat,gwork,vwork,Csw,eta,chi,seed)
 end function
 real(8) function gauge_loss(u,beta) result(value)
  type(g_field0),intent(inout)::u(4)
  real(8),intent(in)::beta
  real(8)::plaq
  call meas1(u,plaq)
  value=6d0*beta*NV*(1d0-plaq)
 end function
 subroutine reverse_gauge(u,du,beta)
  type(g_field0),intent(inout)::u(4),du(4)
  real(8),intent(in)::beta
  call enzyme_autodiff(gauge_loss,enzyme_dup,u,du,enzyme_const,beta)
 end subroutine
 subroutine reverse_bilinear(u,du,eta,chi,seed)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::eta,chi
  real(8),intent(in)::seed
  type(g_field0)::work(4),dwork(4)
  type(f_field)::x,y,dx,dy
  complex(8)::fmat(3,3,NV,6),dfmat(3,3,NV,6),vwork(3,4,NV),dvwork(3,4,NV)
  type(g_field1)::gwork(4),dgwork(4)
  integer mu
  type(g_field0),intent(inout)::du(4)
  do mu=1,4
   work(mu)%g=0;dwork(mu)%g=0;gwork(mu)%g=0;dgwork(mu)%g=0
  enddo
  x%f=0;y%f=0;dx%f=0;dy%f=0;fmat=0;dfmat=0;vwork=0;dvwork=0
  if(cmu/=(0d0,0d0).or.hop/=0.08d0.or.r/=1d0) error stop 'unsupported operator parameters'
  if(any(BC/=[1d0,1d0,1d0,-1d0]))error stop 'unsupported fermion boundary'
  call enzyme_autodiff(clover_bilinear,enzyme_dup,u,du, &
   enzyme_dup,work,dwork,enzyme_dup,x,dx,enzyme_dup,y,dy, &
   enzyme_dup,fmat,dfmat,enzyme_dup,gwork,dgwork,enzyme_dup,vwork,dvwork, &
   enzyme_const,Csw,enzyme_const,eta,enzyme_const,chi,enzyme_const,seed)
 end subroutine
 subroutine reverse_joint(u,du,coefficient,dc,eta,chi,seed)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::eta,chi
  real(8),intent(in)::seed
  type(g_field0)::work(4),dwork(4)
  type(f_field)::x,y,dx,dy
  complex(8)::fmat(3,3,NV,6),dfmat(3,3,NV,6),vwork(3,4,NV),dvwork(3,4,NV)
  type(g_field1)::gwork(4),dgwork(4)
  integer mu
  type(g_field0),intent(inout)::du(4)
  real(8),intent(in)::coefficient
  real(8),intent(inout)::dc
  do mu=1,4
   work(mu)%g=0;dwork(mu)%g=0;gwork(mu)%g=0;dgwork(mu)%g=0
  enddo
  x%f=0;y%f=0;dx%f=0;dy%f=0;fmat=0;dfmat=0;vwork=0;dvwork=0
  if(cmu/=(0d0,0d0).or.hop/=0.08d0.or.r/=1d0) error stop 'unsupported operator parameters'
  if(any(BC/=[1d0,1d0,1d0,-1d0]))error stop 'unsupported fermion boundary'
  if(coefficient/=Csw)error stop 'coefficient differs from prepared operator state'
  call enzyme_autodiff(clover_bilinear,enzyme_dup,u,du, &
   enzyme_dup,work,dwork,enzyme_dup,x,dx,enzyme_dup,y,dy, &
   enzyme_dup,fmat,dfmat,enzyme_dup,gwork,dgwork,enzyme_dup,vwork,dvwork, &
   enzyme_dup,coefficient,dc,enzyme_const,eta,enzyme_const,chi,enzyme_const,seed)
 end subroutine
 subroutine reverse_csw(u,coefficient,dc,eta,chi,seed)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::eta,chi
  real(8),intent(in)::seed
  type(g_field0)::work(4),dwork(4)
  type(f_field)::x,y,dx,dy
  complex(8)::fmat(3,3,NV,6),dfmat(3,3,NV,6),vwork(3,4,NV),dvwork(3,4,NV)
  type(g_field1)::gwork(4),dgwork(4)
  integer mu
  real(8),intent(in)::coefficient
  real(8),intent(inout)::dc
  do mu=1,4
   work(mu)%g=0;dwork(mu)%g=0;gwork(mu)%g=0;dgwork(mu)%g=0
  enddo
  x%f=0;y%f=0;dx%f=0;dy%f=0;fmat=0;dfmat=0;vwork=0;dvwork=0
  if(cmu/=(0d0,0d0).or.hop/=0.08d0.or.r/=1d0) error stop 'unsupported operator parameters'
  if(any(BC/=[1d0,1d0,1d0,-1d0]))error stop 'unsupported fermion boundary'
  if(coefficient/=Csw)error stop 'coefficient differs from prepared operator state'
  call enzyme_autodiff(clover_bilinear,enzyme_const,u, &
   enzyme_dup,work,dwork,enzyme_dup,x,dx,enzyme_dup,y,dy, &
   enzyme_dup,fmat,dfmat,enzyme_dup,gwork,dgwork,enzyme_dup,vwork,dvwork, &
   enzyme_dup,coefficient,dc,enzyme_const,eta,enzyme_const,chi,enzyme_const,seed)
 end subroutine
end module
