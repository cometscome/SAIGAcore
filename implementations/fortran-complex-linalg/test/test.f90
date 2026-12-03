program test
  use application
  use enzyme,only:enzyme_autodiff,enzyme_fwddiff,enzyme_dup,enzyme_const
  use, intrinsic::ieee_arithmetic,only:ieee_is_finite
  implicit none
  complex(c_double_complex)::a(256),b(256),ap(256),bp(256),am(256),bm(256)
  complex(c_double_complex)::a0(256),b0(256)
  complex(c_double_complex)::da(256),db(256),ga(256),gb(256),g0a(256),g0b(256),step,base
  real(c_double)::y,dy,seed,yp,ym,h,fd,gval,err,maxerr,inner
  integer::op,m,n,cases,i,j,part,which,checks
  interface
    subroutine rule_counts(c) bind(C,name='saiga_linalg_rule_counts')
      import c_long_long
      integer(c_long_long)::c(3)
    end subroutine
  end interface
  integer(c_long_long)::counts(3)
  maxerr=0;checks=0;h=1d-6;seed=-1.3d0;base=(.17d0,-.09d0)
  do cases=1,5
    op=cases-1;m=5;n=3
    if(cases==5)then
      op=2;m=3;n=5
    end if
    a=0;b=0;da=0;db=0
    do i=1,m*n
      a(i)=cmplx(sin(.7d0*i),cos(.31d0*i),c_double)
      b(i)=cmplx(cos(.41d0*i),sin(.37d0*i),c_double)
      da(i)=cmplx(sin(.23d0*i),cos(.71d0*i),c_double)
      db(i)=cmplx(cos(.17d0*i),sin(.53d0*i),c_double)
    end do
    do j=1,min(m,n)
      a(j+m*(j-1))=a(j+m*(j-1))+2.0d0*j
    end do
    a0=a;b0=b
    ga=base;gb=base;dy=seed
    call enzyme_autodiff(loss,enzyme_const,op,enzyme_const,m,enzyme_const,n, &
      enzyme_dup,a,ga,enzyme_dup,b,gb,enzyme_dup,y,dy)
    if(dy/=0)error stop 'output seed not consumed'
    g0a=ga-base;g0b=gb-base
    dy=0
    call enzyme_fwddiff(loss,enzyme_const,op,enzyme_const,m,enzyme_const,n, &
      enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,y,dy)
    inner=real(sum(conjg(g0a)*da)+sum(conjg(g0b)*db),c_double)
    call near(seed*dy,inner,2d-10,'duality')
    do which=1,2
      do i=1,m*n
        do part=1,2
          step=cmplx(h,0d0,c_double)
          if(part==2)step=cmplx(0d0,h,c_double)
          ap=a;am=a;bp=b;bm=b
          if(which==1)then
            ap(i)=ap(i)+step;am(i)=am(i)-step;gval=real(g0a(i),c_double)
            if(part==2)gval=aimag(g0a(i))
          else
            bp(i)=bp(i)+step;bm(i)=bm(i)-step;gval=real(g0b(i),c_double)
            if(part==2)gval=aimag(g0b(i))
          end if
          call loss(op,m,n,ap,bp,yp);call loss(op,m,n,am,bm,ym)
          fd=seed*(yp-ym)/(2*h);err=abs(fd-gval);maxerr=max(maxerr,err);checks=checks+1
          call near(fd,gval,3d-8,'coordinate finite difference')
        end do
      end do
    end do
    dy=seed
    call enzyme_autodiff(loss,enzyme_const,op,enzyme_const,m,enzyme_const,n, &
      enzyme_dup,a,ga,enzyme_dup,b,gb,enzyme_dup,y,dy)
    call near(maxval(abs(ga-base-2*g0a)),0d0,2d-11,'accumulate a')
    call near(maxval(abs(gb-base-2*g0b)),0d0,2d-11,'accumulate b')
    ga=0;dy=seed
    call enzyme_autodiff(loss,enzyme_const,op,enzyme_const,m,enzyme_const,n, &
      enzyme_dup,a,ga,enzyme_const,b,enzyme_dup,y,dy)
    call near(maxval(abs(ga-g0a)),0d0,2d-11,'partial activity')
    gb=0;dy=seed
    call enzyme_autodiff(loss,enzyme_const,op,enzyme_const,m,enzyme_const,n, &
      enzyme_const,a,enzyme_dup,b,gb,enzyme_dup,y,dy)
    call near(maxval(abs(gb-g0b)),0d0,2d-11,'partial activity b')
    da=0;db=0;dy=999
    call enzyme_fwddiff(loss,enzyme_const,op,enzyme_const,m,enzyme_const,n, &
      enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,y,dy)
    call near(dy,0d0,1d-13,'zero tangent')
    if(any(a/=a0).or.any(b/=b0))error stop 'input modified'
    print *,'case',op,m,n,'passed'
  end do
  call rule_counts(counts)
  if(any(counts<=0))error stop 'custom rule was not exercised'
  print *,'coordinate_checks',checks,'max_fd_error',maxerr
  print *,'rule_counts',counts
  print '(A)','FORTRAN_PASS'
contains
  subroutine near(a,b,tol,label)
    real(c_double),intent(in)::a,b,tol
    character(*),intent(in)::label
    if(.not.ieee_is_finite(a-b).or.abs(a-b)>tol)then
      print *,label,a,b,abs(a-b)
      error stop 'mismatch'
    end if
  end subroutine
end program
