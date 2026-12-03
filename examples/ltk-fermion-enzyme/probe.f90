program probe
 use ltk_fermion_bridge
 use enzyme
 implicit none
 type(g_field0)::u(4),du(4)
 type(f_field)::eta,chi
 integer mu,i
 real(8)::s0,sp,sm,h
 call initialize_parameters()
 do mu=1,4
  u(mu)%g=(0d0,0d0);du(mu)%g=(0d0,0d0)
  u(mu)%parity=0;u(mu)%direction=mu
  do i=1,3
   u(mu)%g(i,i,:,:,:,:)=(1d0,0d0)
  enddo
 enddo
 eta%f=(0.2d0,0.3d0);chi%f=(0.4d0,-0.1d0)
 s0=bilinear(u,eta,chi,1d0)
 call enzyme_autodiff(bilinear,enzyme_dup,u,du,enzyme_const,eta,enzyme_const,chi,enzyme_const,1d0)
 h=1d-5
 u(4)%g(1,1,1,1,1,NT)=u(4)%g(1,1,1,1,1,NT)+h
 sp=bilinear(u,eta,chi,1d0)
 u(4)%g(1,1,1,1,1,NT)=u(4)%g(1,1,1,1,1,NT)-2*h
 sm=bilinear(u,eta,chi,1d0)
 print *,s0,du(4)%g(1,1,1,1,1,NT),(sp-sm)/(2*h)
end program
