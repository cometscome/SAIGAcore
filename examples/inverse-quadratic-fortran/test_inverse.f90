! Native primal-only solver and independent dense-solve reference.
module solve_fixture
  use bilinear_ad
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: solver_calls=0
contains
  subroutine matrix(u,d)
    complex(real64), intent(in) :: u(2)
    complex(real64), intent(out) :: d(n,n)
    complex(real64) :: e(n)
    integer :: j
    do j=1,n
      e=0
      e(j)=1
      call apply_d(u,e,d(:,j))
    end do
  end subroutine

  subroutine prepare(u,phi,tolerance,maxiter,chi,eta,residual,iterations,ok)
    complex(real64), intent(in) :: u(2),phi(n)
    real(real64), intent(in) :: tolerance
    integer, intent(in) :: maxiter
    complex(real64), intent(out) :: chi(n),eta(n)
    real(real64), intent(out) :: residual
    integer, intent(out) :: iterations
    logical, intent(out) :: ok
    complex(real64) :: d(n,n),a(n,n),r(n),p(n),q(n)
    real(real64) :: rr,next_rr,denom,alpha,scale
    solver_calls=solver_calls+1
    call matrix(u,d)
    a=matmul(conjg(transpose(d)),d)
    chi=0
    r=phi
    p=r
    rr=real(dot_product(r,r),real64)
    scale=sqrt(rr)
    iterations=0
    do while(sqrt(rr)>tolerance*scale .and. iterations<maxiter)
      q=matmul(a,p)
      denom=real(dot_product(p,q),real64)
      if(.not.ieee_is_finite(denom) .or. denom<=0) exit
      alpha=rr/denom
      chi=chi+alpha*p
      r=r-alpha*q
      next_rr=real(dot_product(r,r),real64)
      p=r+(next_rr/rr)*p
      rr=next_rr
      iterations=iterations+1
    end do
    eta=matmul(d,chi)
    r=phi-matmul(a,chi)
    residual=sqrt(real(dot_product(r,r),real64))/max(scale,tiny(scale))
    ok=ieee_is_finite(residual) .and. residual<=tolerance
  end subroutine

  ! Solve D^dagger eta=phi independently by dense elimination, S=||eta||^2.
  real(real64) function action_reference(u,phi) result(s)
    complex(real64), intent(in) :: u(2),phi(n)
    complex(real64) :: d(n,n),a(n,n),b(n),eta(n),row(n),entry,factor
    integer :: i,k,pivot
    call matrix(u,d)
    a=conjg(transpose(d))
    b=phi
    do k=1,n
      pivot=k-1+maxloc(abs(a(k:n,k)),dim=1)
      if(abs(a(pivot,k))<1.0e-14_real64) error stop 'singular reference'
      row=a(k,:); a(k,:)=a(pivot,:); a(pivot,:)=row
      entry=b(k); b(k)=b(pivot); b(pivot)=entry
      do i=k+1,n
        factor=a(i,k)/a(k,k)
        a(i,k:n)=a(i,k:n)-factor*a(k,k:n)
        b(i)=b(i)-factor*b(k)
      end do
    end do
    eta=0
    do i=n,1,-1
      eta(i)=(b(i)-sum(a(i,i+1:n)*eta(i+1:n)))/a(i,i)
    end do
    s=real(dot_product(eta,eta),real64)
  end function

  ! A bounded fixture driver, not a public SAIGA or generic solve rule.
  subroutine value_gradient(u,phi,tolerance,maxiter,seed,value,du,ok)
    complex(real64), intent(in) :: u(2),phi(n)
    real(real64), intent(in) :: tolerance,seed
    integer, intent(in) :: maxiter
    real(real64), intent(out) :: value
    complex(real64), intent(inout) :: du(2)
    logical, intent(out) :: ok
    complex(real64) :: chi(n),eta(n)
    real(real64) :: residual
    integer :: iterations
    value=0
    call prepare(u,phi,tolerance,maxiter,chi,eta,residual,iterations,ok)
    if(.not.ok) return
    value=real(dot_product(phi,chi),real64)
    call reverse_bilinear(u,du,eta,chi,seed)
  end subroutine
end module

program test_inverse
  use solve_fixture
  implicit none
  complex(real64) :: u(2),saved_u(2),phi(n),chi(n),eta(n),gradient(2),du(2)
  complex(real64) :: up(2),um(2),delta,baseline(2),saved_chi(n),saved_eta(n)
  real(real64) :: residual,fd,component,error,maximum,value,h,local_fd,loose_error
  real(real64), parameter :: steps(3)=[1.0e-3_real64,1.0e-4_real64,1.0e-5_real64]
  real(real64), parameter :: tolerances(3)=[1.0e-2_real64,1.0e-6_real64,1.0e-12_real64]
  integer :: i,j,k,part,iterations,before
  logical :: ok
  u=[cmplx(0.3_real64,-0.2_real64,real64),cmplx(-0.4_real64,0.1_real64,real64)]
  saved_u=u
  do i=1,n
    phi(i)=cmplx(sin(real(i,real64)),cos(real(2*i,real64)),real64)
  end do
  call prepare(u,phi,1.0e-12_real64,50,chi,eta,residual,iterations,ok)
  if(.not.ok) error stop 'tight solve did not converge'
  print *, 'CG relative true residual, iterations:',residual,iterations
  saved_chi=chi; saved_eta=eta
  gradient=0
  before=solver_calls
  call reverse_bilinear(u,gradient,eta,chi,1.0_real64)
  if(solver_calls/=before) error stop 'reverse called solver'
  if(any(chi/=saved_chi).or.any(eta/=saved_eta).or.any(u/=saved_u)) error stop 'mutated saved input'
  value=real(dot_product(phi,chi),real64)
  if(abs(value-action_reference(u,phi))>1.0e-12_real64) error stop 'primal action mismatch'
  if(abs(bilinear(u,eta,chi,1.0_real64)+2*value)>1.0e-12_real64) error stop 'bilinear value convention'
  print *, 'True action and derivative-only scalar:',value,bilinear(u,eta,chi,1.0_real64)
  do k=1,3
    h=steps(k)
    maximum=0
    do j=1,2
      do part=1,2
        delta=cmplx(h,0.0_real64,real64)
        component=real(gradient(j),real64)
        if(part==2) then
          delta=cmplx(0.0_real64,h,real64)
          component=aimag(gradient(j))
        end if
        up=u; um=u
        up(j)=up(j)+delta; um(j)=um(j)-delta
        ! Each reference evaluation solves afresh at the perturbed operator.
        fd=(action_reference(up,phi)-action_reference(um,phi))/(2*h)
        local_fd=(bilinear(up,eta,chi,1.0_real64)-bilinear(um,eta,chi,1.0_real64))/(2*h)
        error=abs(component-fd)/(1+abs(fd))
        if(.not.ieee_is_finite(error).or.error>2.0e-7_real64) error stop 'full action FD mismatch'
        if(abs(component-local_fd)>1.0e-10_real64) error stop 'local bilinear FD mismatch'
        maximum=max(maximum,error)
      end do
    end do
    print *, 'FD step, max scaled error (four real coordinates):',h,maximum
  end do
  baseline=[cmplx(0.7_real64,-0.2_real64,real64),cmplx(-0.1_real64,0.4_real64,real64)]
  du=baseline
  call reverse_bilinear(u,du,eta,chi,0.37_real64)
  call reverse_bilinear(u,du,eta,chi,0.37_real64)
  if(maxval(abs(du-baseline-0.74_real64*gradient))>1.0e-12_real64) error stop 'seed/accumulation mismatch'
  du=baseline
  call value_gradient(u,phi,1.0e-12_real64,1,1.0_real64,value,du,ok)
  if(ok.or.any(du/=baseline)) error stop 'failed solve must reject before gradient write'
  print *, 'PASS failed solve rejects before gradient writes; seed and accumulation'
  do k=1,3
    call prepare(u,phi,tolerances(k),50,chi,eta,residual,iterations,ok)
    if(.not.ok) error stop 'tolerance sweep did not converge'
    du=0
    call reverse_bilinear(u,du,eta,chi,1.0_real64)
    loose_error=maxval(abs(du-gradient))
    if(.not.ieee_is_finite(loose_error)) error stop 'nonfinite tolerance error'
    print *, 'Tolerance, true residual, iterations, gradient difference:', &
      tolerances(k),residual,iterations,loose_error
  end do
  du=0
  call value_gradient(u,phi,1.0e-12_real64,50,1.0_real64,value,du,ok)
  if(.not.ok.or.maxval(abs(du-gradient))>1.0e-12_real64) error stop 'driver mismatch'
  print *, 'PASS inverse quadratic: native CG outside AD, complex operator AD inside'
end program
