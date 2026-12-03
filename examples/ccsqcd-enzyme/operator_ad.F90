#include "config.h"
#include "fields.h"
! Original arithmetic is included below, without edits to the .h90 files.
! Serial geometry is fixed. Instrumentation is replaced by a zero clock only
! in this numerical module; the separately compiled benchmark keeps its clock.
module ccs_operator_ad
  use iso_c_binding, only: c_double, c_double_complex
  use lattice_class, only: COL,SPIN,NT,NTH,NX,NY,NZ,NX1,NY1,NZ1,NDIM,CLSP,CLSPH
#ifdef CCS_CLOVER
  use lattice_class, only: isx,isy,isz,ist,imunu
#endif
  use enzyme, only: enzyme_autodiff,enzyme_dup,enzyme_const
  implicit none
  integer, parameter :: ipeo=0
  real(8) :: copyftime=0,copygtime=0
#ifdef CCS_MPI
  interface
    subroutine halo_g(e,o) bind(C,name='ccs_halo_g')
      import c_double_complex
      complex(c_double_complex) :: e(*),o(*)
    end subroutine
    subroutine halo_s(e,o) bind(C,name='ccs_halo_s')
      import c_double_complex
      complex(c_double_complex) :: e(*),o(*)
    end subroutine
  end interface
#endif
contains
  real(c_double) function variant() bind(C,name='ccs_variant')
#ifdef CCS_CLOVER
    variant=1.0d0
#else
    variant=0.0d0
#endif
  end function

  subroutine refresh_gauge(ue,uo)
    complex(8), intent(inout) :: ue UHALO,uo UHALO
    integer :: mu
#ifdef CCS_MPI
    call halo_g(ue,uo)
#else
    do mu=1,NDIM
      call copy_u(ue,mu,0)
      call copy_u(uo,mu,1)
    end do
#endif
  end subroutine
  subroutine xclock(value,kind)
    real(8), intent(out) :: value
    integer, intent(in) :: kind
    value=0.0d0
  end subroutine

  subroutine identity_clover(f)
    complex(8), intent(out) :: f CPACK
    f=0
    f(1,:,:,:,:,:)=0.5d0
    f(7,:,:,:,:,:)=0.5d0
    f(12,:,:,:,:,:)=0.5d0
    f(16,:,:,:,:,:)=0.5d0
    f(19,:,:,:,:,:)=0.5d0
    f(21,:,:,:,:,:)=0.5d0
  end subroutine

  subroutine pack_u(u,ue,uo)
    complex(8), intent(in) :: u UOWN
    complex(8), intent(out) :: ue UHALO,uo UHALO
    integer :: x,y,z,t,p
    ue=0;uo=0
    do x=1,NX
    do y=1,NY
    do z=1,NZ
    do t=1,NT
      p=mod(x+y+z+t,2)
      if(p==0) then
        ue(:,:,t/2,z,y,x,:)=u(:,:,t,z,y,x,:)
      else
        uo(:,:,t/2,z,y,x,:)=u(:,:,t,z,y,x,:)
      end if
    end do
    end do
    end do
    end do
  end subroutine

  subroutine pack_s(s,se,so)
    complex(8), intent(in) :: s SOWN
    complex(8), intent(out) :: se SHALO,so SHALO
    integer :: x,y,z,t
    se=0;so=0
    do x=1,NX
    do y=1,NY
    do z=1,NZ
    do t=1,NT
      if(mod(x+y+z+t,2)==0) then
        se(:,:,t/2,z,y,x)=s(:,:,t,z,y,x)
      else
        so(:,:,t/2,z,y,x)=s(:,:,t,z,y,x)
      end if
    end do
    end do
    end do
    end do
  end subroutine

  subroutine unpack_s(se,so,s)
    complex(8), intent(in) :: se SHALO,so SHALO
    complex(8), intent(out) :: s SOWN
    integer :: x,y,z,t
    do x=1,NX
    do y=1,NY
    do z=1,NZ
    do t=1,NT
      if(mod(x+y+z+t,2)==0) then
        s(:,:,t,z,y,x)=se(:,:,t/2,z,y,x)
      else
        s(:,:,t,z,y,x)=so(:,:,t/2,z,y,x)
      end if
    end do
    end do
    end do
    end do
  end subroutine

  subroutine apply_d(u,kappa,s,out) bind(C,name='ccs_apply_d')
    complex(c_double_complex), intent(in) :: u UOWN,s SOWN
    real(c_double), intent(in) :: kappa
    complex(c_double_complex), intent(out) :: out SOWN
    complex(8) :: ue UHALO,uo UHALO,se SHALO,so SHALO,he SHALO,ho SHALO,f CPACK
#ifdef CCS_CLOVER
    complex(8) :: ce SHALO,co SHALO,cout SOWN
    complex(8) :: ucle(COL,COL,NTH,NZ,NY,NX,6),uclo(COL,COL,NTH,NZ,NY,NX,6)
    complex(8) :: f1(6,6,NTH*NZ*NY*NX),f2(6,6,NTH*NZ*NY*NX)
#endif
    integer :: mu
    call pack_u(u,ue,uo)
    call refresh_gauge(ue,uo)
    call pack_s(s,se,so)
#ifdef CCS_MPI
    call halo_s(se,so)
#else
    call copy_y(se,0)
    call copy_y(so,1)
#endif
    call identity_clover(f)
    he=0;ho=0
    call mult_eo_tzyx(so,he,ue,uo,0,f)
    call mult_eo_tzyx(se,ho,uo,ue,1,f)
    call unpack_s(he,ho,out)
#ifdef CCS_CLOVER
    call clover(ucle,uclo,ue,uo)
    call clover_f1f2(kappa,1.0d0,f1,f2,ucle)
    call full2linear_clv(f1,f2,f,0)
    call mult_fclinv(se,ce,f,0)
    call clover_f1f2(kappa,1.0d0,f1,f2,uclo)
    call full2linear_clv(f1,f2,f,1)
    call mult_fclinv(so,co,f,1)
    call unpack_s(ce,co,cout)
    out=cout-kappa*out
#else
    out=s-kappa*out
#endif
  end subroutine

  real(8) function bilinear(u,kappa,left,right,seed) result(value)
    complex(8), intent(in) :: u UOWN,left SOWN,right SOWN
    real(8), intent(in) :: kappa,seed
    complex(8) :: out SOWN
    call apply_d(u,kappa,right,out)
    value=-2.0d0*seed*real(sum(conjg(left)*out),8)
  end function

  subroutine reverse_both(u,du,kappa,dk,left,right,seed) bind(C,name='ccs_reverse_both')
    complex(c_double_complex), intent(in) :: u UOWN,left SOWN,right SOWN
    complex(c_double_complex), intent(inout) :: du UOWN
    real(c_double), intent(in) :: kappa,seed
    real(c_double), intent(inout) :: dk
    call enzyme_autodiff(bilinear,enzyme_dup,u,du,enzyme_dup,kappa,dk, &
      enzyme_const,left,enzyme_const,right,enzyme_const,seed)
  end subroutine

  subroutine reverse_u(u,du,kappa,left,right,seed) bind(C,name='ccs_reverse_u')
    complex(c_double_complex), intent(in) :: u UOWN,left SOWN,right SOWN
    complex(c_double_complex), intent(inout) :: du UOWN
    real(c_double), intent(in) :: kappa,seed
    call enzyme_autodiff(bilinear,enzyme_dup,u,du,enzyme_const,kappa, &
      enzyme_const,left,enzyme_const,right,enzyme_const,seed)
  end subroutine

  subroutine reverse_k(u,kappa,dk,left,right,seed) bind(C,name='ccs_reverse_k')
    complex(c_double_complex), intent(in) :: u UOWN,left SOWN,right SOWN
    real(c_double), intent(in) :: kappa,seed
    real(c_double), intent(inout) :: dk
    call enzyme_autodiff(bilinear,enzyme_const,u,enzyme_dup,kappa,dk, &
      enzyme_const,left,enzyme_const,right,enzyme_const,seed)
  end subroutine

#ifndef CCS_MPI
#include "copy_u.h90"
#include "copy_y.h90"
#endif
#include "mult_eo_tzyx.h90"
#ifdef CCS_CLOVER
#include "clover.h90"
#include "clover_f1f2.h90"
#include "full2linear_clv.h90"
#include "mult_fclinv.h90"
#endif
end module
