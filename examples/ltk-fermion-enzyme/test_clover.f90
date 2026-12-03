program test_clover
 use fermion_reference
 implicit none
 type(g_field0)::u(4),saved(4),du(4),gauge(4),direction(4)
 type(f_field)::phi,a,b,y,z,eta,chi,old_eta,old_chi
 real(8)::coefficients(6),c0,dc,dc_only,value,residual,err,sp,sm,h,exact_c,pair,combined,baseline
 integer trial,mu,ix,iy,iz,it,i,j,k,part
 logical ok
 call initialize_parameters()
 call init_fields(u,phi,a,b)
 saved=u
 coefficients=[0d0,1d-6,-.5d0,.5d0,1d0,1.7d0]
 do mu=1,4
  direction(mu)%g=0
  do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do j=1,3;do i=1,3
   k=i+3*j+7*ix+11*iy+13*iz+17*it+19*mu
   direction(mu)%g(i,j,ix,iy,iz,it)=cmplx(.1d0*sin(real(k,8)),.1d0*cos(real(2*k,8)),8)
  enddo;enddo;enddo;enddo;enddo;enddo
 enddo
 do trial=1,size(coefficients)
  c0=coefficients(trial);Csw=c0
  call apply_original(u,b,y,.false.)
  call apply_reference(u,b,z,.false.)
  err=maxval(abs(y%f(:,1:NX,1:NY,1:NZ,1:NT,:)-z%f(:,1:NX,1:NY,1:NZ,1:NT,:)))
  call require(err,3d-13,'independent clover W')
  call apply_original(u,a,y,.true.)
  call apply_reference(u,a,z,.true.)
  err=maxval(abs(y%f(:,1:NX,1:NY,1:NZ,1:NT,:)-z%f(:,1:NX,1:NY,1:NZ,1:NT,:)))
  call require(err,3d-13,'independent clover Wdag')
  call apply_original(u,b,z,.false.)
  call require(abs(a*z-y*b)/(1+abs(a*z)),3d-13,'clover adjoint')
  call prepare_solve(u,phi,eta,chi,value,residual,ok)
  if(.not.ok)error stop 'clover solve'
  old_eta=eta;old_chi=chi
  if(NV==16.and.trial==5)then
   sp=action_dense(u,phi)
   call require(abs(value-sp)/(1+abs(sp)),3d-12,'clover dense action')
   print *, 'CLOVER dense action, CG action:',sp,value
  endif
  do mu=1,4
   du(mu)%g=0;gauge(mu)%g=0
  enddo
  dc=0;dc_only=0
  call reverse_joint(u,du,c0,dc,eta,chi,1d0)
  call reverse_bilinear(u,gauge,eta,chi,1d0)
  call reverse_csw(u,c0,dc_only,eta,chi,1d0)
  call require(abs(dc-dc_only),3d-11,'Csw-only vs joint AD')
  pair=0
  do mu=1,4
   call require(maxval(abs(du(mu)%g-gauge(mu)%g)),3d-11,'gauge-only vs joint AD')
   call require(maxval(abs(u(mu)%g-saved(mu)%g)),0d0,'unchanged gauge input')
   pair=pair+real(sum(conjg(du(mu)%g)*direction(mu)%g),8)
  enddo
  Csw=1d0;call apply_original(u,chi,y,.false.)
  Csw=0d0;call apply_original(u,chi,z,.false.)
  y%f=y%f-z%f;exact_c=-2d0*real(eta*y,8)
  Csw=c0
  call require(abs(dc-exact_c)/(1+abs(exact_c)),3d-12,'independent coefficient insertion')
  print *, 'CLOVER coefficient/action/residual/dSdc:',c0,value,residual,dc
  do k=3,5
   h=10d0**(-k)
   Csw=c0+h;sp=action_original(u,phi)
   Csw=c0-h;sm=action_original(u,phi)
   Csw=c0
   err=abs((sp-sm)/(2*h)-dc)/(1+abs(dc))
   call require(err,3d-6,'Csw fresh-solve FD')
   print *, 'CSW_FD coefficient/step/scaled error:',c0,h,err
   do mu=1,4
    u(mu)%g=saved(mu)%g+h*direction(mu)%g
   enddo
   sp=action_original(u,phi)
   do mu=1,4
    u(mu)%g=saved(mu)%g-h*direction(mu)%g
   enddo
   sm=action_original(u,phi);u=saved
   err=abs((sp-sm)/(2*h)-pair)/(1+abs(pair))
   call require(err,3d-6,'clover U fresh-solve directional FD')
   print *, 'CLOVER_U_FD coefficient/step/scaled error:',c0,h,err
  enddo
  h=1d-4;combined=pair+.31d0*dc
  do mu=1,4
   u(mu)%g=saved(mu)%g+h*direction(mu)%g
  enddo
  Csw=c0+.31d0*h;sp=action_original(u,phi)
  do mu=1,4
   u(mu)%g=saved(mu)%g-h*direction(mu)%g
  enddo
  Csw=c0-.31d0*h;sm=action_original(u,phi)
  u=saved;Csw=c0
  call require(abs((sp-sm)/(2*h)-combined)/(1+abs(combined)),3d-6,'joint direction FD')
  do mu=1,4
   gauge(mu)%g=0
   gauge(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=cmplx(.2d0,-.1d0,8)
  enddo
  baseline=.23d0;dc_only=baseline
  call reverse_joint(u,gauge,c0,dc_only,eta,chi,.37d0)
  call reverse_joint(u,gauge,c0,dc_only,eta,chi,.37d0)
  call require(abs(dc_only-baseline-.74d0*dc),3d-11,'scalar seed accumulation')
  do mu=1,4
   gauge(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=gauge(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)-cmplx(.2d0,-.1d0,8)
   call require(maxval(abs(gauge(mu)%g-.74d0*du(mu)%g)),3d-11,'gauge seed accumulation')
   gauge(mu)%g=du(mu)%g;gauge(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=0
   call require(maxval(abs(gauge(mu)%g)),3d-12,'clover overwritten ghost seeds')
  enddo
  call require(abs(c0-coefficients(trial))+abs(Csw-c0),0d0,'unchanged coefficient')
  call require(maxval(abs(eta%f-old_eta%f))+maxval(abs(chi%f-old_chi%f)),0d0,'unchanged saved vectors')
 enddo
 print *, 'PASS clover independent primal, U/Csw/joint AD, fresh solves, seeds and state; shape:',NX,NY,NZ,NT
contains
 subroutine require(error,tolerance,name)
  real(8),intent(in)::error,tolerance
  character(*),intent(in)::name
  if(.not.ieee_is_finite(error).or.error>tolerance)then
   print *, 'FAIL ',name,error,tolerance
   error stop
  endif
 end subroutine
end program
