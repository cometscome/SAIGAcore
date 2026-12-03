program test_complex_blas
  use iso_fortran_env, only: real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use enzyme, only: enzyme_autodiff,enzyme_dup,enzyme_const
  use complex_blas_application
  implicit none
  complex(real64) :: a(2,2),b(2,2),c(2,2),a0(2,2),b0(2,2),c0(2,2),cp(2,2)
  complex(real64) :: da(2,2),db(2,2),dc(2,2),alpha,beta,dalpha,dbeta
  complex(real64) :: z(14),zp(14),zm(14),g(14),baseline(14),outseed(2,2),step
  complex(real64) :: betas(3),alpha0,beta0
  character :: flags(3),ta,tb
  real(real64) :: h,fd,actual,err,maxerr,maxprimal,y,yref,yp,ym
  integer :: i,j,p,q,r,coord,part,checks,cases
  flags=['N','T','C'];betas=[(0.0_real64,0.0_real64),(1.0_real64,0.0_real64),(0.3_real64,0.1_real64)]
  do j=1,2
    do i=1,2
      a0(i,j)=cmplx(0.2_real64*i+0.1_real64*j,-0.3_real64*i+0.2_real64*j,real64)
      b0(i,j)=cmplx(-0.1_real64*i+0.4_real64*j,0.2_real64*i+0.1_real64*j,real64)
      c0(i,j)=cmplx(0.1_real64*i,-0.2_real64*j,real64)
      outseed(i,j)=cmplx(0.13_real64*i,-0.07_real64*j,real64)
    end do
  end do
  baseline=(0.17_real64,-0.09_real64);baseline(9:12)=0
  h=1e-6_real64;maxerr=0;maxprimal=0;checks=0;cases=0
  do p=1,3
    do q=1,3
      do r=1,3
        ta=flags(p);tb=flags(q);alpha0=(0.7_real64,-0.2_real64);beta0=betas(r)
        z=[reshape(a0,[4]),reshape(b0,[4]),reshape(c0,[4]),alpha0,beta0]
        call unpack(z,a,b,c,alpha,beta)
        y=loss(a,b,c,ta,tb,alpha,beta)
        call reference(z,ta,tb,cp,yref)
        err=max(abs(y-yref),maxval(abs(c-cp)));maxprimal=max(maxprimal,err)
        if (.not.ieee_is_finite(err).or.err>1e-12_real64) error stop 'primal mismatch'
        ! Nonzero A/B/coefficient input baselines; dc is an output seed for mutated C.
        call unpack(z,a,b,c,alpha,beta)
        da=reshape(baseline(1:4),[2,2]);db=reshape(baseline(5:8),[2,2]);dc=outseed
        dalpha=baseline(13);dbeta=baseline(14)
        call enzyme_autodiff(loss,enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,c,dc, &
          enzyme_const,ta,enzyme_const,tb,enzyme_dup,alpha,dalpha,enzyme_dup,beta,dbeta)
        g=[reshape(da,[4]),reshape(db,[4]),reshape(dc,[4]),dalpha,dbeta]-baseline
        do coord=1,14
          do part=1,2
            step=cmplx(h,0.0_real64,real64)
            if(part==2) step=cmplx(0.0_real64,h,real64)
            zp=z;zm=z;zp(coord)=zp(coord)+step;zm(coord)=zm(coord)-step
            yp=value(zp,ta,tb,outseed);ym=value(zm,ta,tb,outseed);fd=(yp-ym)/(2*h)
            actual=real(g(coord),real64);if(part==2)actual=aimag(g(coord))
            err=abs(fd-actual);maxerr=max(maxerr,err);checks=checks+1
            if(.not.ieee_is_finite(err).or.err>2e-8_real64) then
              print *, 'FAIL ',ta,tb,r,coord,part,fd,actual,err
              error stop 'finite difference mismatch'
            end if
          end do
        end do
        ! Repeat with reset primals and same output seed: input baselines accumulate once per call.
        call unpack(z,a,b,c,alpha,beta);dc=outseed
        call enzyme_autodiff(loss,enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,c,dc, &
          enzyme_const,ta,enzyme_const,tb,enzyme_dup,alpha,dalpha,enzyme_dup,beta,dbeta)
        err=max(maxval(abs(reshape(da,[4])-baseline(1:4)-2*g(1:4))), &
          maxval(abs(reshape(db,[4])-baseline(5:8)-2*g(5:8))), &
          abs(dalpha-baseline(13)-2*g(13)),abs(dbeta-baseline(14)-2*g(14)))
        if(.not.ieee_is_finite(err).or.err>1e-12_real64)error stop 'accumulation mismatch'
        ! A-only requested input, with active C workspace; other arguments stay constant.
        call unpack(z,a,b,c,alpha,beta);da=0;dc=outseed
        call enzyme_autodiff(loss,enzyme_dup,a,da,enzyme_const,b,enzyme_dup,c,dc, &
          enzyme_const,ta,enzyme_const,tb,enzyme_const,alpha,enzyme_const,beta)
        err=maxval(abs(reshape(da,[4])-g(1:4)))
        if(.not.ieee_is_finite(err).or.err>1e-12_real64)error stop 'partial activity mismatch'
        if(any(a/=a0).or.any(b/=b0).or.alpha/=alpha0.or.beta/=beta0)error stop 'primal modified'
        ! Overwrite operands after GEMM; the custom boundary must own its saved values.
        call unpack(z,a,b,c,alpha,beta);da=0;db=0;dc=outseed;dalpha=0;dbeta=0
        call enzyme_autodiff(loss_overwrite,enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,c,dc, &
          enzyme_const,ta,enzyme_const,tb,enzyme_dup,alpha,dalpha,enzyme_dup,beta,dbeta)
        err=maxval(abs([reshape(da,[4]),reshape(db,[4]),reshape(dc,[4]),dalpha,dbeta]-g))
        if(.not.ieee_is_finite(err).or.err>1e-12_real64)error stop 'saved operands mismatch'
        cases=cases+1
      end do
    end do
  end do
  print *, 'PASS primal / accumulation / partial activity / saved inputs: cases=',cases
  print *, 'PASS real/imag finite differences: coordinates=',checks
  print *, 'MAX_PRIMAL_ERROR=',maxprimal
  print *, 'MAX_FD_ERROR=',maxerr
contains
  subroutine unpack(z,a,b,c,alpha,beta)
    complex(real64),intent(in)::z(14)
    complex(real64),intent(out)::a(2,2),b(2,2),c(2,2),alpha,beta
    a=reshape(z(1:4),[2,2]);b=reshape(z(5:8),[2,2]);c=reshape(z(9:12),[2,2]);alpha=z(13);beta=z(14)
  end subroutine
  function elem(a,i,j,t)result(v)
    complex(real64),intent(in)::a(2,2)
    integer,intent(in)::i,j
    character,intent(in)::t
    complex(real64)::v
    if(t=='N')then
      v=a(i,j)
    else
      v=a(j,i)
      if(t=='C')v=conjg(v)
    end if
  end function
  subroutine reference(z,ta,tb,c,y)
    complex(real64),intent(in)::z(14)
    character,intent(in)::ta,tb
    complex(real64),intent(out)::c(2,2)
    real(real64),intent(out)::y
    complex(real64)::a(2,2),b(2,2),oldc(2,2),alpha,beta,s
    integer::i,j,k
    call unpack(z,a,b,oldc,alpha,beta)
    do j=1,2
      do i=1,2
        s=0
        do k=1,2
          s=s+elem(a,i,k,ta)*elem(b,k,j,tb)
        end do
        c(i,j)=alpha*s+beta*oldc(i,j)
      end do
    end do
    y=sum(real(conjg(c)*c,real64))
  end subroutine
  function value(z,ta,tb,seed)result(y)
    complex(real64),intent(in)::z(14),seed(2,2)
    character,intent(in)::ta,tb
    complex(real64)::a(2,2),b(2,2),c(2,2),alpha,beta
    real(real64)::y
    call unpack(z,a,b,c,alpha,beta)
    y=loss(a,b,c,ta,tb,alpha,beta)
    y=y+sum(real(conjg(seed)*c,real64))
  end function
end program
