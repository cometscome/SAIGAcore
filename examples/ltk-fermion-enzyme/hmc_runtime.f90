! A new standalone LTK HMC driver using original stepu and either original
! analytic forces or Enzyme-generated gauge and fermion gradients.
module hmc_runtime
 use fermion_reference
 use hmc_mod, only:p,phi_h=>phi,eta_h=>eta,xi_h=>xi,beta,betamd,dtau,fac,a_field
 use aniso, only:gamma_G
 use iso_fortran_env, only:int64
 implicit none
 type(g_field0)::config(4)
 common /config/ config
contains
 subroutine current_force(ad,which)
  logical,intent(in)::ad
  integer,intent(in)::which ! 1 gauge, 2 fermion, 3 both
  type(g_field0)::du(4),u(4)
  type(f_field)::v,w
  type(g_field1)::product,projected
  type(a_field)::algebra
  real(8)::value,residual,scale,r1,r2,r3
  integer mu,ix,iy,iz,it,site
  logical ok
  if(.not.ad)then
   if(which/=2)call stepp(1d0)
   if(which/=1)then
    eta_h%f=0;xi_h%f=0
    call steppf(1d0)
    ! Enforce the same true-residual checks on the baseline force path.
    u=config
    scale=max(sqrt(real(phi_h*phi_h,8)),tiny(1d0))
    call apply_original(u,eta_h,v,.true.)
    v%f=v%f-phi_h%f;r1=sqrt(real(v*v,8))/scale
    call apply_original(u,xi_h,v,.false.)
    w%f=v%f-eta_h%f;r2=sqrt(real(w*w,8))/max(sqrt(real(eta_h*eta_h,8)),tiny(1d0))
    call apply_original(u,v,w,.true.)
    w%f=w%f-phi_h%f;r3=sqrt(real(w*w,8))/scale
    residual=max(r1,r2,r3)
    if(.not.ieee_is_finite(residual).or.residual>1d-12)error stop 'analytic force solve residual'
   endif
   return
  endif
  u=config
  do mu=1,4
   du(mu)%g=0
  enddo
  if(which/=2)call reverse_gauge(u,du,beta)
  if(which/=1)then
   call prepare_solve(u,phi_h,eta_h,xi_h,value,residual,ok)
   if(.not.ok)error stop 'AD force solve residual'
   call reverse_bilinear(u,du,eta_h,xi_h,1d0)
  endif
  do mu=1,4
   site=0
   do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX
    site=site+1
    product%g(:,:,site)=matmul(u(mu)%g(:,:,ix,iy,iz,it),conjg(transpose(du(mu)%g(:,:,ix,iy,iz,it))))
   enddo;enddo;enddo;enddo
   call projlink(product,projected,NV)
   call algblink(projected,algebra,NV)
   ! For Ta=lambda_a/2: dS/dq_a=-algblink(TAH(U Gdag))_a/2.
   p(mu)%a=p(mu)%a+(.5d0*dtau)*algebra%a
  enddo
 end subroutine
 real(8) function hamiltonian() result(h)
  type(g_field0)::u(4)
  type(f_field)::a,b
  real(8)::residual
  logical ok
  integer mu
  u=config
  call prepare_solve(u,phi_h,a,b,h,residual,ok)
  if(.not.ok)error stop 'energy solve residual'
  h=h+gauge_loss(u,beta)
  do mu=1,4
   h=h+.5d0*sum(p(mu)%a**2)
  enddo
  if(.not.ieee_is_finite(h))error stop 'nonfinite Hamiltonian'
 end function
 subroutine trajectory(ad,steps,step_size)
  logical,intent(in)::ad
  integer,intent(in)::steps
  real(8),intent(in)::step_size
  integer k
  dtau=step_size;fac=-dtau*betamd/6d0
  do k=1,steps
   call stepu(.5d0)
   call current_force(ad,3)
   call stepu(.5d0)
   call check_state()
  enddo
 end subroutine
 subroutine check_state()
  integer mu
  do mu=1,4
   if(.not.all(ieee_is_finite(real(config(mu)%g,8))).or. &
      .not.all(ieee_is_finite(aimag(config(mu)%g))).or. &
      .not.all(ieee_is_finite(p(mu)%a)))error stop 'nonfinite HMC state'
  enddo
 end subroutine
 real(8) function gaussian_value() result(z)
  real(8)::a,b
  call random_number(a);call random_number(b)
  z=sqrt(-2d0*log(max(a,tiny(a))))*cos(2d0*acos(-1d0)*b)
 end function
 subroutine reset_rng()
  integer::n,j
  integer,allocatable::seed(:)
  call random_seed(size=n)
  allocate(seed(n))
  do j=1,n
   seed(j)=7919+104729*j
  enddo
  call random_seed(put=seed)
 end subroutine
 subroutine refresh()
  type(f_field)::noise
  integer mu,j,k,ix,iy,iz,it,i,a
  do mu=1,4;do j=1,NV;do k=1,8
   p(mu)%a(k,j)=gaussian_value()
  enddo;enddo;enddo
  noise%f=0
  do a=1,4;do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do i=1,3
   noise%f(i,ix,iy,iz,it,a)=cmplx(gaussian_value(),gaussian_value(),8)/sqrt(2d0)
  enddo;enddo;enddo;enddo;enddo;enddo
  call mkfmunu(config,hop,Csw)
  call wxvect(phi_h,noise,3)
 end subroutine
 subroutine setup()
  type(g_field0)::u(4)
  type(f_field)::dummy,a,b
  character(64)::setting
  integer status,ios
  call initialize_parameters()
  Csw=1d0
  call get_environment_variable("LTK_CSW",setting,status=status)
  if(status==0)then
   read(setting,*,iostat=ios) Csw
   if(ios/=0)error stop "invalid LTK_CSW"
  endif
  if(.not.ieee_is_finite(Csw))error stop "nonfinite Csw"
  print *, "HMC_PARAMETERS shape/Csw:",NX,NY,NZ,NT,Csw
  beta=1.9d0;betamd=beta;gamma_G=1d0
  call init_fields(u,dummy,a,b)
  call set_config(u)
  call reset_rng()
  call refresh()
 end subroutine
 subroutine chain(ad,count,steps,step_size)
  logical,intent(in)::ad
  integer,intent(in)::count,steps
  real(8),intent(in)::step_size
  type(g_field0)::old(4)
  real(8)::h0,h1,random,prob,plaq
  integer j
  logical accepted
  call setup()
  do j=1,count
   if(j>1)call refresh()
   old=config;h0=hamiltonian()
   call trajectory(ad,steps,step_size)
   h1=hamiltonian()
   prob=exp(min(0d0,h0-h1))
   call random_number(random)
   accepted=random<prob
   if(.not.accepted)config=old
   call meas1(config,plaq)
   if(.not.ieee_is_finite(h1).or..not.ieee_is_finite(plaq))error stop 'nonfinite HMC'
   write(*,'(a,1x,l1,1x,i0,1x,6(es24.16,1x),l1)') 'HMC',ad,j,h0,h1,h1-h0,prob,random,plaq,accepted
  enddo
 end subroutine
end module
