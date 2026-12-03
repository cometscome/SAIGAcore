program test_operator
 use fermion_reference
 implicit none
 type(g_field0)::u(4),base(4),du(4),direction(4)
 type(f_field)::phi,a,b,y,z,eta,chi
 real(8)::err,value,residual,pair,h,sp,sm
 integer mu,ix,iy,iz,it,i,j,k
 logical ok
 call initialize_parameters()
 Csw=1d0
 call init_fields(u,phi,a,b)
 base=u
 call apply_original(u,b,y,.false.)
 call apply_reference(u,b,z,.false.)
 err=maxval(abs(y%f(:,1:NX,1:NY,1:NZ,1:NT,:)-z%f(:,1:NX,1:NY,1:NZ,1:NT,:)))
 call check(err,2d-13)
 call apply_original(u,a,y,.true.)
 call apply_reference(u,a,z,.true.)
 err=maxval(abs(y%f(:,1:NX,1:NY,1:NZ,1:NT,:)-z%f(:,1:NX,1:NY,1:NZ,1:NT,:)))
 call check(err,2d-13)
 call apply_original(u,b,z,.false.)
 err=abs(a*z-y*b)/(1+abs(a*z))
 call check(err,2d-13)
 call prepare_solve(u,phi,eta,chi,value,residual,ok)
 if(.not.ok)error stop 'operator test solve'
 pair=0
 do mu=1,4
  du(mu)%g=0;direction(mu)%g=0
  do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do j=1,3;do i=1,3
   k=i+3*j+7*ix+11*iy+13*iz+17*it+19*mu
   direction(mu)%g(i,j,ix,iy,iz,it)=cmplx(.1d0*sin(real(k,8)),.1d0*cos(real(2*k,8)),8)
  enddo;enddo;enddo;enddo;enddo;enddo
 enddo
 call reverse_bilinear(u,du,eta,chi,1d0)
 do mu=1,4
  pair=pair+real(sum(conjg(du(mu)%g)*direction(mu)%g),8)
 enddo
 do k=3,5
  h=10d0**(-k)
  do mu=1,4
   u(mu)%g=base(mu)%g+h*direction(mu)%g
  enddo
  sp=action_original(u,phi)
  do mu=1,4
   u(mu)%g=base(mu)%g-h*direction(mu)%g
  enddo
  sm=action_original(u,phi)
  err=abs((sp-sm)/(2*h)-pair)/(1+abs(pair))
  call check(err,3d-6)
  print *, 'OPERATOR fresh-solve direction step/scaled error:',h,err
 enddo
 print *, 'PASS independent W, Wdag, adjoint and inverse-action direction on shape:',NX,NY,NZ,NT
contains
 subroutine check(error,tolerance)
  real(8),intent(in)::error,tolerance
  if(.not.ieee_is_finite(error).or.error>tolerance)then
   print *, 'FAIL operator check',error,tolerance
   error stop
  endif
 end subroutine
end program
