program probe
  use iso_fortran_env, only: real64
  use complex_blas_application
  use enzyme, only: enzyme_autodiff,enzyme_dup,enzyme_const
  implicit none
  complex(real64) :: a(2,2),b(2,2),c(2,2),da(2,2),db(2,2),dc(2,2),alpha,beta
  integer :: i,j
  do j=1,2
    do i=1,2
      a(i,j)=cmplx(0.2_real64*i+0.1_real64*j,-0.3_real64*i+0.2_real64*j,real64)
      b(i,j)=cmplx(-0.1_real64*i+0.4_real64*j,0.2_real64*i+0.1_real64*j,real64)
    end do
  end do
  alpha=(0.7_real64,-0.2_real64)
  c=(0.1_real64,-0.2_real64); da=0;db=0;dc=0;beta=(0.3_real64,0.1_real64)
  call enzyme_autodiff(loss,enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,c,dc, &
    enzyme_const,'N',enzyme_const,'N',enzyme_const,alpha,enzyme_const,beta)
  print *, 'da=',da
  print *, 'db=',db
  print *, 'dc=',dc
end program
