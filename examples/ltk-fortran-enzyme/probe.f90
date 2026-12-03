program probe
  use ltk_gauge_bridge
  use enzyme, only: enzyme_autodiff, enzyme_dup, enzyme_const
  implicit none
  type(g_field0) :: u(4), du(4), up(4), um(4)
  real(8) :: beta,s,sp,sm,h
  integer :: mu,i,j,x,y,z,t
  beta=1.9d0
  h=1.0d-5
  do mu=1,4
    u(mu)%g=cmplx(0.0d0,0.0d0,kind=8)
    u(mu)%direction=mu
    u(mu)%parity=0
    du(mu)=u(mu)
    do t=1,NT
      do z=1,NZ
        do y=1,NY
          do x=1,NX
            do j=1,3
              do i=1,3
                u(mu)%g(i,j,x,y,z,t)=cmplx( &
                  0.08d0*sin(real(i+3*j+7*x+11*y+13*z+17*t+19*mu,8)), &
                  0.08d0*cos(real(2*i+j+5*x+3*y+7*z+11*t+13*mu,8)),kind=8)
                if(i==j) u(mu)%g(i,j,x,y,z,t)=u(mu)%g(i,j,x,y,z,t)+1.0d0
              end do
            end do
          end do
        end do
      end do
    end do
  end do
  s=gauge_action(u,beta)
  call enzyme_autodiff(gauge_action,enzyme_dup,u,du,enzyme_const,beta)
  up=u
  um=u
  up(1)%g(1,2,1,1,1,1)=up(1)%g(1,2,1,1,1,1)+h
  um(1)%g(1,2,1,1,1,1)=um(1)%g(1,2,1,1,1,1)-h
  sp=gauge_action(up,beta)
  sm=gauge_action(um,beta)
  print *, 'action=',s,' AD=',du(1)%g(1,2,1,1,1,1),' FD(real)=',(sp-sm)/(2*h)
end program
