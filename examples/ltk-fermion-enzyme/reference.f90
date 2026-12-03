module fermion_reference
 use ltk_fermion_bridge
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
 integer,parameter::nf=12*NV
contains
 subroutine apply_original(u,x,y,adjoint)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::x
  type(f_field),intent(out)::y
  logical,intent(in)::adjoint
  type(f_field)::work
  type(g_field0)::links(4)
  call set_config(u)
  links=u
  call mkfmunu(links,hop,Csw)
  work%f=x%f
  call wxvect(y,work,merge(3,2,adjoint))
 end subroutine
 subroutine apply_reference(u,x,y,adjoint)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::x
  type(f_field),intent(out)::y
  logical,intent(in)::adjoint
  complex(8)::pauli(2,2,3),gm(4,4,4),ident(4,4),v(3,4),vp(3,4),vm(3,4),gmat(3,3)
  integer::site(4),plus(4),minus(4),dims(4),ix,iy,iz,it,mu,nu,a,b
  complex(8)::q(3,3),f(3,3),sigma(4,4),local_x(3,4)
  real(8)::sp,sm,gs(4)
  dims=[NX,NY,NZ,NT];gs=[-1d0,-1d0,1d0,1d0]
  ident=0;pauli=0;gm=0
  do a=1,4
   ident(a,a)=1
  enddo
  pauli(1,2,1)=1;pauli(2,1,1)=1
  pauli(1,2,2)=(0d0,-1d0);pauli(2,1,2)=(0d0,1d0)
  pauli(1,1,3)=1;pauli(2,2,3)=-1
  do mu=1,3
   gm(1:2,3:4,mu)=(0d0,-1d0)*pauli(:,:,mu)
   gm(3:4,1:2,mu)=(0d0,1d0)*pauli(:,:,mu)
  enddo
  gm(1,3,4)=-1;gm(2,4,4)=-1;gm(3,1,4)=-1;gm(4,2,4)=-1
  y%f=0
  do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX
   site=[ix,iy,iz,it]
   v=x%f(:,ix,iy,iz,it,:)
   if(adjoint) then
    do a=1,4
     v(:,a)=gs(a)*v(:,a)
    enddo
   endif
   do mu=1,4
    plus=site;minus=site
    plus(mu)=modulo(site(mu),dims(mu))+1
    minus(mu)=modulo(site(mu)-2,dims(mu))+1
    sp=1;sm=1
    if(mu==4.and.site(mu)==dims(mu))sp=-1
    if(mu==4.and.site(mu)==1)sm=-1
    gmat=u(mu)%g(:,:,ix,iy,iz,it)
    vp=sp*matmul(gmat,x%f(:,plus(1),plus(2),plus(3),plus(4),:))
    gmat=conjg(transpose(u(mu)%g(:,:,minus(1),minus(2),minus(3),minus(4))))
    vm=sm*matmul(gmat,x%f(:,minus(1),minus(2),minus(3),minus(4),:))
    if(adjoint)then
     do a=1,4
      vp(:,a)=gs(a)*vp(:,a);vm(:,a)=gs(a)*vm(:,a)
     enddo
    endif
    do a=1,4;do b=1,4
     v(:,a)=v(:,a)-hop*((ident(a,b)-gm(a,b,mu))*vp(:,b)+(ident(a,b)+gm(a,b,mu))*vm(:,b))
    enddo;enddo
   enddo
   local_x=x%f(:,ix,iy,iz,it,:)
   if(adjoint)then
    do a=1,4
     local_x(:,a)=gs(a)*local_x(:,a)
    enddo
   endif
   do mu=1,3;do nu=mu+1,4
    q=path_product(u,site,[mu,nu,-mu,-nu])+path_product(u,site,[nu,-mu,-nu,mu])+ &
      path_product(u,site,[-mu,-nu,mu,nu])+path_product(u,site,[-nu,mu,nu,-mu])
    f=cmplx(0d0,.125d0*hop*Csw,8)*(q-conjg(transpose(q)))
    sigma=cmplx(0d0,.5d0,8)*(matmul(gm(:,:,mu),gm(:,:,nu))-matmul(gm(:,:,nu),gm(:,:,mu)))
    do a=1,4;do b=1,4
     v(:,a)=v(:,a)+sigma(a,b)*matmul(f,local_x(:,b))
    enddo;enddo
   enddo;enddo
   if(adjoint)then
    do a=1,4
     v(:,a)=gs(a)*v(:,a)
    enddo
   endif
   y%f(:,ix,iy,iz,it,:)=v
  enddo;enddo;enddo;enddo
 end subroutine
 function path_product(u,start,path) result(product)
  type(g_field0),intent(in)::u(4)
  integer,intent(in)::start(4),path(4)
  complex(8)::product(3,3),link(3,3)
  integer site(4),dims(4),k,mu,i
  dims=[NX,NY,NZ,NT];site=start;product=0
  do i=1,3
   product(i,i)=1
  enddo
  do k=1,4
   mu=abs(path(k))
   if(path(k)<0)site(mu)=modulo(site(mu)-2,dims(mu))+1
   link=u(mu)%g(:,:,site(1),site(2),site(3),site(4))
   if(path(k)<0)link=conjg(transpose(link))
   product=matmul(product,link)
   if(path(k)>0)site(mu)=modulo(site(mu),dims(mu))+1
  enddo
  if(any(site/=start))error stop 'reference loop not closed'
 end function
 subroutine prepare_solve(u,phi,eta,chi,value,residual,ok)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::phi
  type(f_field),intent(out)::eta,chi
  real(8),intent(out)::value,residual
  logical,intent(out)::ok
  type(f_field)::rhs,v,w
  real(8)::scale,r1,r2,r3
  call set_config(u)
  eta%f=0;chi%f=0;rhs%f=phi%f
  call cg0(eta,rhs,2)
  rhs%f=eta%f
  call cg0(chi,rhs,1)
  scale=max(sqrt(real(phi*phi,8)),tiny(1d0))
  call apply_original(u,eta,v,.true.)
  v%f=v%f-phi%f;r1=sqrt(real(v*v,8))/scale
  call apply_original(u,chi,v,.false.)
  w%f=v%f-eta%f;r2=sqrt(real(w*w,8))/max(sqrt(real(eta*eta,8)),tiny(1d0))
  call apply_original(u,v,w,.true.)
  w%f=w%f-phi%f;r3=sqrt(real(w*w,8))/scale
  residual=max(r1,r2,r3)
  ok=ieee_is_finite(residual).and.residual<1d-12
  value=real(eta*eta,8)
 end subroutine
 real(8) function action_original(u,phi) result(value)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::phi
  type(f_field)::eta,chi
  real(8)::residual
  logical ok
  call prepare_solve(u,phi,eta,chi,value,residual,ok)
  if(.not.ok)error stop 'original factor solves failed'
 end function
 subroutine pack(x,v)
  type(f_field),intent(in)::x
  complex(8),intent(out)::v(nf)
  v=reshape(x%f(:,1:NX,1:NY,1:NZ,1:NT,:),[nf])
 end subroutine
 subroutine unpack(v,x)
  complex(8),intent(in)::v(nf)
  type(f_field),intent(out)::x
  x%f=0
  x%f(:,1:NX,1:NY,1:NZ,1:NT,:)=reshape(v,[3,NX,NY,NZ,NT,4])
 end subroutine
 real(8) function action_dense(u,phi) result(value)
  type(g_field0),intent(in)::u(4)
  type(f_field),intent(in)::phi
  complex(8)::d(nf,nf),v(nf),rhs(nf),row(nf),factor,entry
  type(f_field)::x,y
  integer::j,k,i,pivot
  do j=1,nf
   v=0;v(j)=1
   call unpack(v,x)
   call apply_reference(u,x,y,.true.)
   call pack(y,d(:,j))
  enddo
  call pack(phi,rhs)
  do k=1,nf
   pivot=k-1+maxloc(abs(d(k:nf,k)),dim=1)
   if(abs(d(pivot,k))<1d-14)error stop 'singular dense operator'
   row=d(k,:);d(k,:)=d(pivot,:);d(pivot,:)=row
   entry=rhs(k);rhs(k)=rhs(pivot);rhs(pivot)=entry
   do i=k+1,nf
    factor=d(i,k)/d(k,k)
    d(i,k:nf)=d(i,k:nf)-factor*d(k,k:nf)
    rhs(i)=rhs(i)-factor*rhs(k)
   enddo
  enddo
  v=0
  do i=nf,1,-1
   v(i)=(rhs(i)-sum(d(i,i+1:nf)*v(i+1:nf)))/d(i,i)
  enddo
  rhs=v
  value=real(dot_product(rhs,rhs),8)
 end function
 subroutine init_fields(u,phi,a,b)
  type(g_field0),intent(out)::u(4)
  type(f_field),intent(out)::phi,a,b
  integer mu,ix,iy,iz,it,i,j,s,k
  real(8)::angle,phase,rot(3,3)
  complex(8)::diag(3,3)
  do mu=1,4
   u(mu)%g=(7d0,-9d0);u(mu)%parity=0;u(mu)%direction=mu
   do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX
    k=ix+7*iy+11*iz+13*it+17*mu
    angle=.2d0*sin(real(k,8));phase=.15d0*cos(real(k,8))
    rot=0;diag=0
    rot(1,1)=cos(angle);rot(2,2)=cos(angle);rot(3,3)=1
    rot(1,2)=sin(angle);rot(2,1)=-sin(angle)
    diag(1,1)=exp(cmplx(0d0,phase,8));diag(2,2)=exp(cmplx(0d0,-phase,8));diag(3,3)=1
    u(mu)%g(:,:,ix,iy,iz,it)=matmul(rot,diag)
   enddo;enddo;enddo;enddo
  enddo
  phi%f=(9d0,-3d0);a%f=phi%f;b%f=phi%f
  do s=1,4;do it=1,NT;do iz=1,NZ;do iy=1,NY;do ix=1,NX;do i=1,3
   k=i+3*s+5*ix+7*iy+11*iz+13*it
   phi%f(i,ix,iy,iz,it,s)=cmplx(sin(.17d0*k),cos(.13d0*k),8)
   a%f(i,ix,iy,iz,it,s)=cmplx(sin(.11d0*k),cos(.19d0*k),8)
   b%f(i,ix,iy,iz,it,s)=cmplx(sin(.23d0*k),cos(.29d0*k),8)
  enddo;enddo;enddo;enddo;enddo;enddo
 end subroutine
end module
