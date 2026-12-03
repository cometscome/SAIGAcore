#include "fields.h"
! This translation unit and the original solver are compiled WITHOUT Enzyme.
module ccs_solver_bridge
  use iso_c_binding, only: c_double,c_double_complex,c_int
  use lattice_class
  use ccs_qcd_solver_bench_class, only: initset,assign_inv_mult_wd,clover,clvinv
  use ccs_operator_ad, only: pack_u,pack_s,unpack_s,identity_clover,refresh_gauge
  implicit none
#ifdef CCS_MPI
  interface
    subroutine mpi_prepare(nx,ny,nz,nt,px,py,pz) bind(C,name='ccs_mpi_prepare')
      import c_int
      integer(c_int), value :: nx,ny,nz,nt,px,py,pz
    end subroutine
  end interface
#endif
contains
  subroutine setup() bind(C,name='ccs_setup')
    call initset
#ifdef CCS_MPI
    call mpi_prepare(NX,NY,NZ,NT,NDIMX,NDIMY,NDIMZ)
#endif
    copyftime=0;copygtime=0
    mult_iter=0
    open(22,status='scratch',form='formatted')
  end subroutine

  subroutine solve(u,kappa,b,x,tol,iterations) bind(C,name='ccs_solve')
    complex(c_double_complex), intent(in) :: u UOWN,b SOWN
    complex(c_double_complex), intent(out) :: x SOWN
    real(c_double), intent(in) :: kappa,tol
    integer(c_int), intent(out) :: iterations
    complex(8) :: ue UHALO,uo UHALO,be SHALO,bo SHALO,xe SHALO,xo SHALO,f CPACK
#ifdef CCS_CLOVER
    complex(8) :: fo CPACK
    complex(8) :: ucle(COL,COL,NTH,NZ,NY,NX,6),uclo(COL,COL,NTH,NZ,NY,NX,6)
    real(8) :: logdet
#endif
    real(8) :: flop,etime
    integer :: mu
    call pack_u(u,ue,uo)
    call refresh_gauge(ue,uo)
    call pack_s(b,be,bo)
    call identity_clover(f)
    xe=0;xo=0
#ifdef CCS_CLOVER
    call clover(ucle,uclo,ue,uo)
    call clvinv(kappa,1.0d0,f,fo,ucle,uclo,logdet,0)
    call assign_inv_mult_wd(tol,iterations,flop,etime,kappa,be,bo,xe,xo,ue,uo,0,f,fo)
#else
    call assign_inv_mult_wd(tol,iterations,flop,etime,kappa,be,bo,xe,xo,ue,uo,0,f,f)
#endif
    call unpack_s(xe,xo,x)
  end subroutine
end module
