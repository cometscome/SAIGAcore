module mpi_application
 use iso_c_binding
 use saiga_mpi_complex_linalg
 use enzyme,only:enzyme_autodiff,enzyme_fwddiff,enzyme_dup,enzyme_const
 implicit none
 type,bind(C)::metadata
  integer(c_int64_t)::h,hp
  integer(c_int)::kind,na,nb,nu,nv,nc,r,rank,np
  type(c_ptr)::ucol,cidx
 end type
contains
 subroutine mpi_loss(p,a,b,y) bind(C)
  type(metadata),intent(in)::p
  complex(c_double_complex),intent(in)::a(*),b(*)
  real(c_double),intent(out)::y
  complex(c_double_complex)::u(256),v(256),c(256),w
  real(c_double)::s(32),local,global,weighted,scale
  integer(c_int),pointer::ucol(:),cidx(:)
  integer::i,j,k
  call c_f_pointer(p%ucol,ucol,[p%nu])
  if(p%kind==3)then
   call c_f_pointer(p%cidx,cidx,[p%nc])
  else
   call c_f_pointer(p%cidx,cidx,[p%nu])
  end if
  call saiga_mpi_apply(p%h,a,b,u,s,v)
  local=0
  if(p%kind==3)then
   do i=1,p%nu
    j=ucol(i)+1;scale=0
    if(j<p%r)scale=sqrt(s(j))
    u(i)=u(i)*scale
   end do
   call saiga_mpi_apply(p%hp,u,v,c,s,v)
   do i=1,p%nc
    k=cidx(i);w=cmplx(.1d0+.001d0*k,-.07d0+.0003d0*k,c_double)
    local=local+real(conjg(w)*c(i),c_double)
   end do
   do i=1,p%r
    local=local+.03d0*(p%rank+1)/(p%np*(p%np+1)/2d0)*i*s(i)
   end do
  else
   do i=1,p%nu
    k=cidx(i);w=cmplx(.1d0+.001d0*k,-.07d0+.0003d0*k,c_double)
    local=local+real(conjg(w)*u(i),c_double)
   end do
  end if
  global=0
  call saiga_mpi_sum(p%h,local,global)
  weighted=global*(p%rank+1)/(p%np*(p%np+1)/2d0)
  call saiga_mpi_sum(p%h,weighted,y)
 end subroutine
 subroutine mpi_forward(p,a,da,b,db,y,dy) bind(C)
  type(metadata),intent(in)::p
  complex(c_double_complex)::a(*),da(*),b(*),db(*)
  real(c_double)::y,dy
  call enzyme_fwddiff(mpi_loss,enzyme_const,p,enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,y,dy)
 end subroutine
 subroutine mpi_reverse(p,a,ga,b,gb,y,dy,mode) bind(C)
  type(metadata),intent(in)::p
  complex(c_double_complex)::a(*),ga(*),b(*),gb(*)
  real(c_double)::y,dy
  integer(c_int),value::mode
  if(mode==1)then
   call enzyme_autodiff(mpi_loss,enzyme_const,p,enzyme_dup,a,ga,enzyme_const,b,enzyme_dup,y,dy)
  else if(mode==2)then
   call enzyme_autodiff(mpi_loss,enzyme_const,p,enzyme_const,a,enzyme_dup,b,gb,enzyme_dup,y,dy)
  else
   call enzyme_autodiff(mpi_loss,enzyme_const,p,enzyme_dup,a,ga,enzyme_dup,b,gb,enzyme_dup,y,dy)
  end if
 end subroutine
end module
