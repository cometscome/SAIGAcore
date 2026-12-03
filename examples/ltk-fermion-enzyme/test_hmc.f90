program test_hmc
 use hmc_runtime
 implicit none
 type(g_field0)::initial_u(4),ua(4),uf(4)
 type(a_field)::p0(4),pa(4)
 type(f_field)::phi0
 real(8)::error,h0,h1,da,db,original_reverse,step,energy_errors(3),t0,t1,times(7,2),tmp
 integer::mu,mode,level,steps,which,trial,rep,i,j
 integer(int64)::start,finish,rate
 call setup()
 initial_u=config;p0=p;phi0=phi_h
 dtau=1d0;fac=-betamd/6d0
 do which=1,3
  do mu=1,4
   p(mu)%a=0
  enddo
  call current_force(.false.,which)
  pa=p
  do mu=1,4
   p(mu)%a=0
  enddo
  call current_force(.true.,which)
  error=0
  do mu=1,4
   if(.not.all(ieee_is_finite(p(mu)%a)).or..not.all(ieee_is_finite(pa(mu)%a)))error stop 'nonfinite force'
   error=max(error,maxval(abs(p(mu)%a-pa(mu)%a)))
  enddo
  print *, 'FORCE kind (1 gauge/2 fermion/3 both), max abs difference:',which,error
  call require(error,3d-6,'force comparison')
 enddo
 do level=1,3
  steps=4*2**(level-1);step=.2d0/steps
  config=initial_u;p=p0;phi_h=phi0
  h0=hamiltonian()
  call trajectory(.false.,steps,step)
  h1=hamiltonian();da=h1-h0
  ua=config;pa=p
  call trajectory(.false.,steps,-step)
  original_reverse=0
  do mu=1,4
   original_reverse=max(original_reverse,maxval(abs(config(mu)%g-initial_u(mu)%g)),maxval(abs(p(mu)%a-p0(mu)%a)))
  enddo
  print *, 'ORIGINAL REVERSE dt/state error:',step,original_reverse
  config=initial_u;p=p0;phi_h=phi0
  call trajectory(.true.,steps,step)
  h1=hamiltonian();db=h1-h0
  error=0
  do mu=1,4
   error=max(error,maxval(abs(config(mu)%g-ua(mu)%g)),maxval(abs(p(mu)%a-pa(mu)%a)))
  enddo
  energy_errors(level)=abs(db)
  print *, 'TRAJECTORY dt/steps/dH original/dH AD/state difference:',step,steps,da,db,error
  call require(error,2d-5,'trajectory agreement')
  call trajectory(.true.,steps,-step)
  error=0
  do mu=1,4
   error=max(error,maxval(abs(config(mu)%g-initial_u(mu)%g)),maxval(abs(p(mu)%a-p0(mu)%a)))
  enddo
  print *, 'REVERSE dt/state error:',step,error
  call require(error,max(1d-9,1.25d0*original_reverse),'AD adds no excess reversal error')
 enddo
 print *, 'ENERGY error ratios h/h2:',energy_errors(1)/energy_errors(2),energy_errors(2)/energy_errors(3)
 if(any(energy_errors(1:2)/energy_errors(2:3)<3d0).or.any(energy_errors(1:2)/energy_errors(2:3)>5d0)) &
  error stop 'second order energy scaling'
 ! Same input/zero initial guesses, same residual checks, warmed median wall time.
 call system_clock(count_rate=rate)
 do which=1,4
  do mode=1,2
   config=initial_u;p=p0;phi_h=phi0
   dtau=.025d0;fac=-dtau*betamd/6d0
   if(which<4)then
    call current_force(mode==2,which)
   else
    call trajectory(mode==2,8,.025d0)
   endif
   do trial=1,7
    config=initial_u;p=p0;phi_h=phi0
    call system_clock(start)
    if(which<4)then
     do rep=1,10
      call current_force(mode==2,which)
     enddo
    else
     call trajectory(mode==2,8,.025d0)
    endif
    call system_clock(finish)
    times(trial,mode)=real(finish-start,8)/real(rate,8)
    if(which<4)times(trial,mode)=times(trial,mode)/10
   enddo
   do i=1,6;do j=i+1,7
    if(times(j,mode)<times(i,mode))then
     tmp=times(i,mode);times(i,mode)=times(j,mode);times(j,mode)=tmp
    endif
   enddo;enddo
  enddo
  print *, 'TIMING kind (gauge/fermion/both/MD), original median, AD median, ratio:', &
   which,times(4,1),times(4,2),times(4,2)/times(4,1)
  print *, 'TIMING ranges original/AD:',times(1,1),times(7,1),times(1,2),times(7,2)
 enddo
 print *, 'PASS HMC force, paired trajectories, reversibility, energy scaling; timings recorded'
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
