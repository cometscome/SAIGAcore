program hmc_benchmark
 use hmc_runtime
 implicit none
 character(16)::mode
 logical ad
 integer trial
 integer(int64)::start,finish,rate
 call get_command_argument(1,mode)
 if(trim(mode)/='ad'.and.trim(mode)/='original')error stop 'mode must be ad or original'
 ad=trim(mode)=='ad'
 call chain(ad,4,8,.025d0)
 call system_clock(count_rate=rate)
 do trial=1,7
  call system_clock(start)
  call chain(ad,4,8,.025d0)
  call system_clock(finish)
  write(*,'(a,1x,i0,1x,es24.16)') 'HMC_CHAIN_TIME',trial,real(finish-start,8)/real(rate,8)
 enddo
end program
