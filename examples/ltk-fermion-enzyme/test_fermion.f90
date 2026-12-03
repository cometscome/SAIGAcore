program test_fermion
 use fermion_reference
 implicit none
 type(g_field0)::u(4),du(4),grad(4),saved(4),direction(4),workspace(4)
 type(f_field)::phi,a,b,y,z,eta,chi,hold_eta,hold_chi,scratch1,scratch2
 real(8)::value,dense,residual,err,maxerr,fd,h,sp,sm,component,pair,base,seed
 complex(8)::old,change,c1,c2,link(3,3),rotation(3,3),generator(3,3),tangent(3,3)
 integer mu,ix,iy,iz,it,i,j,part,count,k
 logical ok
 call initialize_parameters()
 Csw=1d0
 call init_fields(u,phi,a,b)
 saved=u
 call apply_original(u,b,y,.false.)
 call apply_reference(u,b,z,.false.)
 err=maxval(abs(y%f(:,1:NX,1:NY,1:NZ,1:NT,:)-z%f(:,1:NX,1:NY,1:NZ,1:NT,:)))
 call require(err,2d-13,'original W vs independent stencil')
 call apply_original(u,a,y,.true.)
 call apply_reference(u,a,z,.true.)
 err=maxval(abs(y%f(:,1:NX,1:NY,1:NZ,1:NT,:)-z%f(:,1:NX,1:NY,1:NZ,1:NT,:)))
 call require(err,2d-13,'original Wdag vs independent stencil')
 call apply_original(u,b,z,.false.)
 c1=a*z;c2=y*b
 call require(abs(c1-c2)/(1+abs(c1)),2d-13,'Dirac adjoint identity')
 do mu=1,4
  du(mu)%g=0
 enddo
 call reverse_bilinear(u,du,a,b,1d0)
 sp=-2d0*real(a*z,8)
 call require(abs(bilinear(u,workspace,scratch1,scratch2,a,b,1d0)-sp)/(1+abs(sp)),2d-13,'bound vs original bilinear')
 maxerr=0;count=0;h=1d-5
 do mu=1,4;do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do j=1,3;do i=1,3
  old=u(mu)%g(i,j,ix,iy,iz,it)
  do part=1,2
   change=cmplx(h,0d0,8);component=real(du(mu)%g(i,j,ix,iy,iz,it),8)
   if(part==2)then
    change=cmplx(0d0,h,8);component=aimag(du(mu)%g(i,j,ix,iy,iz,it))
   endif
   u(mu)%g(i,j,ix,iy,iz,it)=old+change
   call apply_original(u,b,y,.false.);sp=-2d0*real(a*y,8)
   u(mu)%g(i,j,ix,iy,iz,it)=old-change
   call apply_original(u,b,y,.false.);sm=-2d0*real(a*y,8)
   u(mu)%g(i,j,ix,iy,iz,it)=old
   fd=(sp-sm)/(2*h)
   err=abs(fd-component)/(1+abs(fd));maxerr=max(maxerr,err)
   call require(err,2d-7,'original bilinear coordinate FD')
   count=count+1
  enddo
 enddo;enddo;enddo;enddo;enddo;enddo;enddo
 print *, 'PASS bilinear coordinates, max scaled error:',count,maxerr
 call prepare_solve(u,phi,eta,chi,value,residual,ok)
 if(.not.ok)error stop 'solve did not converge'
 print *, 'PASS factor solves, combined relative residual:',residual
 dense=action_dense(u,phi)
 call require(abs(value-dense)/(1+abs(dense)),2d-12,'original action vs independent dense')
 print *, 'Action original, independent dense:',value,dense
 hold_eta=eta;hold_chi=chi
 do mu=1,4
  grad(mu)%g=0
 enddo
 call reverse_bilinear(u,grad,eta,chi,1d0)
 maxerr=0;count=0;h=1d-4
 do mu=1,4
 do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do j=1,3;do i=1,3
  old=u(mu)%g(i,j,ix,iy,iz,it)
  do part=1,2
   change=cmplx(h,0d0,8);component=real(grad(mu)%g(i,j,ix,iy,iz,it),8)
   if(part==2)then
    change=cmplx(0d0,h,8);component=aimag(grad(mu)%g(i,j,ix,iy,iz,it))
   endif
   u(mu)%g(i,j,ix,iy,iz,it)=old+change
   sp=action_original(u,phi)
   u(mu)%g(i,j,ix,iy,iz,it)=old-change
   sm=action_original(u,phi)
   u(mu)%g(i,j,ix,iy,iz,it)=old
   fd=(sp-sm)/(2*h)
   err=abs(fd-component)/(1+abs(fd));maxerr=max(maxerr,err)
   call require(err,3d-7,'inverse action coordinate FD')
   count=count+1
  enddo
 enddo;enddo;enddo;enddo;enddo;enddo
 print *, 'Action coordinates completed for direction',mu
 enddo
 print *, 'PASS inverse action coordinates, max scaled error:',count,maxerr
 ! Independent whole-field dense-reference FD, also checks combined perturbations.
 pair=0
 do mu=1,4
  direction(mu)%g=0
  do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do j=1,3;do i=1,3
   k=i+3*j+7*ix+11*iy+13*iz+17*it+19*mu
   direction(mu)%g(i,j,ix,iy,iz,it)=cmplx(.1d0*sin(real(k,8)),.1d0*cos(real(2*k,8)),8)
  enddo;enddo;enddo;enddo;enddo;enddo
  pair=pair+real(sum(conjg(grad(mu)%g)*direction(mu)%g),8)
 enddo
 do k=3,5
  h=10d0**(-k)
  do mu=1,4
   u(mu)%g=saved(mu)%g+h*direction(mu)%g
  enddo
  sp=action_dense(u,phi)
  do mu=1,4
   u(mu)%g=saved(mu)%g-h*direction(mu)%g
  enddo
  sm=action_dense(u,phi)
  u=saved
  err=abs((sp-sm)/(2*h)-pair)/(1+abs(pair))
  call require(err,2d-6,'independent dense directional FD')
  print *, 'Dense direction step, scaled error:',h,err
 enddo
 ! Independent SU(3) left-tangent normalization at a temporal boundary link.
 link=u(4)%g(:,:,NX,1,NZ,NT)
 do part=1,2
  generator=0
  if(part==1)then
   generator(1,1)=.5d0;generator(2,2)=-.5d0
  else
   generator(1,2)=.5d0;generator(2,1)=.5d0
  endif
  tangent=cmplx(0d0,1d0,8)*matmul(generator,link)
  pair=real(sum(conjg(grad(4)%g(:,:,NX,1,NZ,NT))*tangent),8)
  do k=3,5
   h=10d0**(-k)
   rotation=0;rotation(3,3)=1
   if(part==1)then
    rotation(1,1)=exp(cmplx(0d0,h/2,8));rotation(2,2)=conjg(rotation(1,1))
   else
    rotation(1,1)=cos(h/2);rotation(2,2)=cos(h/2)
    rotation(1,2)=cmplx(0d0,sin(h/2),8);rotation(2,1)=rotation(1,2)
   endif
   u(4)%g(:,:,NX,1,NZ,NT)=matmul(rotation,link)
   sp=action_dense(u,phi)
   u(4)%g(:,:,NX,1,NZ,NT)=matmul(conjg(transpose(rotation)),link)
   sm=action_dense(u,phi)
   u(4)%g(:,:,NX,1,NZ,NT)=link
   err=abs((sp-sm)/(2*h)-pair)/(1+abs(pair))
   call require(err,2d-6,'independent SU3 boundary tangent')
   print *, 'SU3 tangent generator, step, scaled error:',part,h,err
  enddo
 enddo
 ! Accumulation uses owned baselines and zero output-ghost seeds.
 do mu=1,4
  du(mu)%g=0
  du(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=cmplx(.2d0*mu,-.1d0*mu,8)
 enddo
 call reverse_bilinear(u,du,eta,chi,.37d0)
 call reverse_bilinear(u,du,eta,chi,.37d0)
 do mu=1,4
  du(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=du(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)-cmplx(.2d0*mu,-.1d0*mu,8)
  call require(maxval(abs(du(mu)%g-.74d0*grad(mu)%g)),2d-11,'seed and accumulation')
  call require(maxval(abs(u(mu)%g-saved(mu)%g)),0d0,'unchanged primal')
  du(mu)%g=grad(mu)%g
  du(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=0
  call require(maxval(abs(du(mu)%g)),1d-12,'zero overwritten ghost sensitivity')
 enddo
 call require(maxval(abs(eta%f-hold_eta%f))+maxval(abs(chi%f-hold_chi%f)),0d0,'saved solve vectors')
 imax=1
 call prepare_solve(u,phi,eta,chi,value,residual,ok)
 if(ok)error stop 'unconverged solve accepted'
 imax=2000
 print *, 'PASS LTK fermion AD, inverse action, seed, accumulation, state, residual rejection'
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
