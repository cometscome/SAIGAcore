module ltk_test_support
  use ltk_gauge_bridge
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
contains
  subroutine check_error(label,error,tolerance)
    character(*),intent(in) :: label
    real(8),intent(in) :: error,tolerance
    if (.not.ieee_is_finite(error) .or. error>tolerance) then
      print *, 'FAIL ',label,': error, tolerance = ',error,tolerance
      error stop 1
    end if
  end subroutine

  subroutine clear_numeric(u)
    type(g_field0),intent(out) :: u(4)
    integer :: mu
    do mu=1,4
      u(mu)%g=cmplx(0.0d0,0.0d0,kind=8)
      u(mu)%parity=0
      u(mu)%direction=mu
    end do
  end subroutine

  logical function owned(x,y,z,t)
    integer,intent(in) :: x,y,z,t
    owned=x>=1.and.x<=NX.and.y>=1.and.y<=NY.and.z>=1.and.z<=NZ.and.t>=1.and.t<=NT
  end function

  subroutine initialize(u,mode)
    type(g_field0),intent(out) :: u(4)
    integer,intent(in) :: mode
    integer :: mu,i,j,x,y,z,t,k
    real(8) :: theta,phi,a,b
    complex(8) :: r12(3,3),r23(3,3),phase(3,3)
    call clear_numeric(u)
    do mu=1,4
      ! Deliberately stale ghosts; the AD call must rebuild them from owned links.
      u(mu)%g=cmplx(7.0d0,-9.0d0,kind=8)
      do t=1,NT
        do z=1,NZ
          do y=1,NY
            do x=1,NX
              if (mode==1) then
                do j=1,3
                  do i=1,3
                    u(mu)%g(i,j,x,y,z,t)=cmplx( &
                      0.08d0*sin(real(i+3*j+7*x+11*y+13*z+17*t+19*mu,8)), &
                      0.08d0*cos(real(2*i+j+5*x+3*y+7*z+11*t+13*mu,8)),kind=8)
                    if(i==j) u(mu)%g(i,j,x,y,z,t)=u(mu)%g(i,j,x,y,z,t)+1.0d0
                  end do
                end do
              else
                k=x+7*y+11*z+13*t+17*mu
                theta=0.27d0*sin(real(k,8))
                phi=0.23d0*cos(real(2*k+1,8))
                a=0.31d0*sin(real(3*k+2,8))
                b=0.19d0*cos(real(5*k+3,8))
                r12=0.0d0; r23=0.0d0; phase=0.0d0
                r12(1,1)=cos(theta); r12(1,2)=sin(theta)
                r12(2,1)=-sin(theta); r12(2,2)=cos(theta); r12(3,3)=1.0d0
                r23(1,1)=1.0d0; r23(2,2)=cos(phi); r23(2,3)=sin(phi)
                r23(3,2)=-sin(phi); r23(3,3)=cos(phi)
                phase(1,1)=exp(cmplx(0.0d0,a,8)); phase(2,2)=exp(cmplx(0.0d0,b,8))
                phase(3,3)=exp(cmplx(0.0d0,-a-b,8))
                u(mu)%g(:,:,x,y,z,t)=matmul(matmul(r12,phase),r23)
              end if
            end do
          end do
        end do
      end do
    end do
  end subroutine

  ! Independent Wilson-loop reference: no LTK shifts, wings, products or meas1.
  real(8) function reference(u,beta) result(s)
    type(g_field0),intent(in) :: u(4)
    real(8),intent(in) :: beta
    integer :: x,y,z,t,mu,nu,q(4),p(4),r(4),sizes(4)
    complex(8) :: loop(3,3)
    sizes=[NX,NY,NZ,NT]
    s=0.0d0
    do t=1,NT
      do z=1,NZ
        do y=1,NY
          do x=1,NX
            q=[x,y,z,t]
            do mu=1,3
              p=q; p(mu)=modulo(q(mu),sizes(mu))+1
              do nu=mu+1,4
                r=q; r(nu)=modulo(q(nu),sizes(nu))+1
                loop=matmul(matmul(matmul(u(mu)%g(:,:,x,y,z,t), &
                  u(nu)%g(:,:,p(1),p(2),p(3),p(4))), &
                  transpose(conjg(u(mu)%g(:,:,r(1),r(2),r(3),r(4))))), &
                  transpose(conjg(u(nu)%g(:,:,x,y,z,t))))
                s=s+beta*(1.0d0-real(loop(1,1)+loop(2,2)+loop(3,3),8)/3.0d0)
              end do
            end do
          end do
        end do
      end do
    end do
  end function

  real(8) function max_owned_difference(a,b) result(e)
    type(g_field0),intent(in) :: a(4),b(4)
    integer :: mu
    e=0.0d0
    do mu=1,4
      e=max(e,maxval(abs(a(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)-b(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT))))
    end do
  end function

  subroutine check_ghost_zero(du)
    type(g_field0),intent(in) :: du(4)
    integer :: mu,x,y,z,t
    real(8) :: e
    e=0.0d0
    do mu=1,4
      do t=0,NT+1
        do z=0,NZ+1
          do y=0,NY+1
            do x=0,NX+1
              if(.not.owned(x,y,z,t)) e=max(e,maxval(abs(du(mu)%g(:,:,x,y,z,t))))
            end do
          end do
        end do
      end do
    end do
    call check_error('overwritten input ghosts',e,1.0d-12)
  end subroutine
end module

program test_ltk
  use ltk_test_support
  use enzyme, only: enzyme_autodiff,enzyme_dup,enzyme_const
  implicit none
  type(g_field0),allocatable :: u(:),du(:),saved(:),up(:),um(:),baseline(:),work(:),weights(:),expected(:)
  real(8) :: beta,s,sref,sp,sm,fd,ad,h,maxerr,maxscaled,err,abserr,lhs,rhs,phase
  real(8),parameter :: steps(3)=[1.0d-3,1.0d-4,1.0d-5]
  complex(8) :: delta,matrix(3,3),tangent(3,3),unit(3,3),e12(3,3),eplus(3,3),eminus(3,3),det
  integer :: mu,i,j,x,y,z,t,mode,part,count,k,hs,xp,yp,zp,tp,generator
  allocate(u(4),du(4),saved(4),up(4),um(4),baseline(4),work(4),weights(4),expected(4))
  if(NBUSH/=1.or.NDW/=1) error stop 'Only NBUSH=1, NDW=1 supported'
  if(any([NX,NY,NZ,NT]<2)) error stop 'Extents must be at least two'
  beta=1.9d0
  print *, 'LTK lattice = ',NX,NY,NZ,NT
  unit=0.0d0
  do i=1,3
    unit(i,i)=1.0d0
  end do

  ! Labelled intended-map test and independent transpose test of actual LTK wings.
  call clear_numeric(u); call clear_numeric(weights); call clear_numeric(expected)
  do mu=1,4
    u(mu)%g=cmplx(-999.0d0,888.0d0,kind=8)
    do t=0,NT+1
      do z=0,NZ+1
        do y=0,NY+1
          do x=0,NX+1
            xp=modulo(x-1,NX)+1; yp=modulo(y-1,NY)+1
            zp=modulo(z-1,NZ)+1; tp=modulo(t-1,NT)+1
            do j=1,3
              do i=1,3
                k=i+10*j+100*x+1000*y+10000*z+100000*t+1000000*mu
                if(owned(x,y,z,t)) u(mu)%g(i,j,x,y,z,t)=cmplx(real(k,8),real(2*k+1,8),8)
                weights(mu)%g(i,j,x,y,z,t)=cmplx(sin(real(k,8)),cos(real(2*k+1,8)),8)
                expected(mu)%g(i,j,xp,yp,zp,tp)=expected(mu)%g(i,j,xp,yp,zp,tp)+weights(mu)%g(i,j,x,y,z,t)
              end do
            end do
          end do
        end do
      end do
    end do
  end do
  saved=u
  do mu=1,4
    call set_wing_g2(u(mu))
    do t=0,NT+1
      do z=0,NZ+1
        do y=0,NY+1
          do x=0,NX+1
            xp=modulo(x-1,NX)+1; yp=modulo(y-1,NY)+1
            zp=modulo(z-1,NZ)+1; tp=modulo(t-1,NT)+1
            call check_error('labelled full halo', &
              maxval(abs(u(mu)%g(:,:,x,y,z,t)-saved(mu)%g(:,:,xp,yp,zp,tp))),0.0d0)
          end do
        end do
      end do
    end do
  end do
  u=saved
  call clear_numeric(du)
  call enzyme_autodiff(halo_objective,enzyme_dup,u,du,enzyme_const,weights)
  err=max_owned_difference(du,expected)
  call check_error('halo transpose',err,2.0d-13)
  call check_ghost_zero(du)
  lhs=halo_objective(u,weights)
  rhs=0.0d0
  do mu=1,4
    rhs=rhs+real(sum(conjg(du(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT))* &
      saved(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)),8)
  end do
  call check_error('halo real inner product',abs(lhs-rhs)/(1.0d0+abs(lhs)),2.0d-12)
  print *, 'PASS labelled 4D wings, transpose, ghost clearing, inner product; max adjoint error=',err

  do mode=1,2
    call initialize(u,mode)
    saved=u
    if(mode==2) then
      err=0.0d0
      do mu=1,4
        do t=1,NT
          do z=1,NZ
            do y=1,NY
              do x=1,NX
                matrix=u(mu)%g(:,:,x,y,z,t)
                det=matrix(1,1)*(matrix(2,2)*matrix(3,3)-matrix(2,3)*matrix(3,2)) &
                  -matrix(1,2)*(matrix(2,1)*matrix(3,3)-matrix(2,3)*matrix(3,1)) &
                  +matrix(1,3)*(matrix(2,1)*matrix(3,2)-matrix(2,2)*matrix(3,1))
                err=max(err,abs(det-1.0d0),maxval(abs(matmul(matrix,transpose(conjg(matrix)))-unit)))
              end do
            end do
          end do
        end do
      end do
      call check_error('SU3 initial field',err,2.0d-14)
    end if
    s=gauge_action(u,beta)
    sref=reference(saved,beta)
    call check_error('independent primal reference',abs(s-sref)/(1.0d0+abs(sref)),2.0d-12)
    u=saved
    call clear_numeric(du)
    call enzyme_autodiff(gauge_action,enzyme_dup,u,du,enzyme_const,beta)
    call check_error('owned primal unchanged',max_owned_difference(u,saved),0.0d0)
    do mu=1,4
      if(u(mu)%parity/=saved(mu)%parity.or.u(mu)%direction/=saved(mu)%direction) error stop 'metadata mutated'
    end do
    call check_ghost_zero(du)
    print *, 'PASS primal/metadata/ghost checks; field mode, S, reference =',mode,s,sref

    ! Every owned real and imaginary coordinate, including all periodic seams.
    maxerr=0.0d0; maxscaled=0.0d0; count=0; h=1.0d-4
    up=u; um=u
    do mu=1,4
      do t=1,NT
        do z=1,NZ
          do y=1,NY
            do x=1,NX
              do j=1,3
                do i=1,3
                  do part=1,2
                    if(part==1) then
                      delta=cmplx(h,0.0d0,8); ad=real(du(mu)%g(i,j,x,y,z,t),8)
                    else
                      delta=cmplx(0.0d0,h,8); ad=aimag(du(mu)%g(i,j,x,y,z,t))
                    end if
                    up(mu)%g(i,j,x,y,z,t)=u(mu)%g(i,j,x,y,z,t)+delta
                    um(mu)%g(i,j,x,y,z,t)=u(mu)%g(i,j,x,y,z,t)-delta
                    sp=gauge_action(up,beta); sm=gauge_action(um,beta)
                    fd=(sp-sm)/(2.0d0*h)
                    abserr=abs(ad-fd); err=abserr/(1.0d0+abs(ad))
                    call check_error('coordinate finite difference',err,2.0d-7)
                    maxerr=max(maxerr,abserr); maxscaled=max(maxscaled,err); count=count+1
                    up(mu)%g(i,j,x,y,z,t)=u(mu)%g(i,j,x,y,z,t)
                    um(mu)%g(i,j,x,y,z,t)=u(mu)%g(i,j,x,y,z,t)
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
    end do
    print *, 'PASS full coordinate FD: mode, count, max abs, max scaled =',mode,count,maxerr,maxscaled

    ! Two reverse calls with a nonzero completed owned-gradient baseline.
    call clear_numeric(baseline)
    do mu=1,4
      baseline(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)=cmplx(0.2d0*mu,-0.1d0*mu,8)
    end do
    work=baseline
    call enzyme_autodiff(gauge_action,enzyme_dup,u,work,enzyme_const,beta)
    call enzyme_autodiff(gauge_action,enzyme_dup,u,work,enzyme_const,beta)
    expected=baseline
    do mu=1,4
      expected(mu)%g=expected(mu)%g+2.0d0*du(mu)%g
    end do
    call check_error('repeated baseline accumulation',max_owned_difference(work,expected),2.0d-11)
    call check_ghost_zero(work)
    print *, 'PASS repeated accumulation and ghost clearing: mode=',mode

    ! Whole-field directional FD against independent periodic-loop reference.
    call initialize(work,1)
    do mu=1,4
      work(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)= &
        work(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)-saved(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)*0.3d0
    end do
    ad=0.0d0
    do mu=1,4
      ad=ad+real(sum(conjg(du(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT))* &
        work(mu)%g(:,:,1:NX,1:NY,1:NZ,1:NT)),8)
    end do
    do hs=1,3
      h=steps(hs); up=u; um=u
      do mu=1,4
        up(mu)%g=up(mu)%g+h*work(mu)%g
        um(mu)%g=um(mu)%g-h*work(mu)%g
      end do
      fd=(reference(up,beta)-reference(um,beta))/(2.0d0*h)
      err=abs(ad-fd)/(1.0d0+abs(ad))
      call check_error('independent directional FD',err,2.0d-6)
      print *, 'PASS independent directional FD: mode, h, AD, FD, scaled error=',mode,h,ad,fd,err
    end do

    if(mode==2) then
      ! SU(3)-preserving left perturbations on a boundary link, diagonal and mixing generators.
      mu=4; x=NX; y=1; z=NZ; t=NT
      matrix=u(mu)%g(:,:,x,y,z,t)
      do generator=1,2
        e12=0.0d0
        if(generator==1) then
          e12(1,1)=1.0d0; e12(2,2)=-1.0d0
        else
          e12(1,2)=1.0d0; e12(2,1)=1.0d0
        end if
        tangent=cmplx(0.0d0,1.0d0,8)*matmul(e12,matrix)
        ad=real(sum(conjg(du(mu)%g(:,:,x,y,z,t))*tangent),8)
        do hs=1,3
          h=steps(hs); eplus=unit; eminus=unit
          if(generator==1) then
            eplus(1,1)=exp(cmplx(0.0d0,h,8)); eplus(2,2)=conjg(eplus(1,1))
            eminus=conjg(eplus)
          else
            eplus(1,1)=cos(h); eplus(2,2)=cos(h)
            eplus(1,2)=cmplx(0.0d0,sin(h),8); eplus(2,1)=eplus(1,2)
            eminus=conjg(eplus)
          end if
          up=u; um=u
          up(mu)%g(:,:,x,y,z,t)=matmul(eplus,matrix)
          um(mu)%g(:,:,x,y,z,t)=matmul(eminus,matrix)
          fd=(reference(up,beta)-reference(um,beta))/(2.0d0*h)
          err=abs(ad-fd)/(1.0d0+abs(ad))
          call check_error('SU3 tangent FD',err,2.0d-6)
          print *, 'PASS SU3 tangent FD: generator, h, AD, FD, scaled error=',generator,h,ad,fd,err
        end do
      end do
    end if
  end do
  print *, 'PASS all LTK Fortran/Enzyme checks'
end program
