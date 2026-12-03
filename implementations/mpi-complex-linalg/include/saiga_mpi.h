#pragma once
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
// Collective, compact local blocks; complex entries are pairs of doubles.
// Input communicator is an MPI Fortran handle, duplicated internally.
// kind: 1 product(m,k)*(k,n), 2 Q-only QR(m,n), 3 SVD(m,n), 4 adjoint(m,n).
int saiga_mpi_init(void);
int saiga_mpi_finalize(void);
int saiga_mpi_world(void);
uint64_t saiga_mpi_grid(int comm_f,int nprow,int npcol,int block);
uint64_t saiga_mpi_plan(uint64_t grid,int kind,int m,int n,int k);
int saiga_mpi_close_plan(uint64_t);
int saiga_mpi_close_grid(uint64_t);
const char*saiga_mpi_error(void);
// info = rank,size,kind,m,n,k; lengths = a,b,u,s,v (unused buffers length 1).
// Collective binding preflight; all ranks enter even if a local shape is wrong.
int saiga_mpi_validate(uint64_t,int local_ok);
int saiga_mpi_info(uint64_t,int*info,int*lengths);
// logical row/column per local element: field 0=a,1=b,2=u,4=v. Zero based.
int saiga_mpi_indices(uint64_t,int field,int*rows,int*cols);
int saiga_mpi_apply_checked(uint64_t,const void*a,const void*b,void*u,double*s,void*v);
int saiga_mpi_jvp_checked(uint64_t,const void*a,const void*da,const void*b,const void*db,void*u,void*du,double*s,double*ds,void*v,void*dv);
// Split reverse: snapshots owned by tape; reverse consumes output seeds.
// active_a/active_b are explicit booleans; baselines are accumulated once.
uint64_t saiga_mpi_aug_checked(uint64_t,const void*a,void*ga,int active_a,const void*b,void*gb,int active_b,void*u,void*gu,double*s,double*gs,void*v,void*gv);
int saiga_mpi_rev_checked(uint64_t tape,void*ga,void*gb,void*gu,double*gs,void*gv);
// Explicit frozen RHS for product plans (e.g. a fixed random sketch).
// Setup copies local numerical storage outside AD; mutation is forbidden with tapes.
int saiga_mpi_set_fixed_rhs(uint64_t,const void*);
void saiga_mpi_fixed_rhs(uint64_t,const void*,void*);
void saiga_mpi_fixed_rhs_fwd(uint64_t,uint64_t,const void*,const void*,void*,void*);
void*saiga_mpi_fixed_rhs_aug(uint64_t,uint64_t,const void*,void*,void*,void*);
void saiga_mpi_fixed_rhs_rev(uint64_t,uint64_t,const void*,void*,void*,void*,void*);
void saiga_mpi_apply(uint64_t,const void*,const void*,void*,double*,void*);
void saiga_mpi_apply_fwd(uint64_t,uint64_t,const void*,const void*,const void*,const void*,void*,void*,double*,double*,void*,void*);
void*saiga_mpi_apply_aug(uint64_t,uint64_t,const void*,void*,const void*,void*,void*,void*,double*,double*,void*,void*);
void saiga_mpi_apply_rev(uint64_t,uint64_t,const void*,void*,const void*,void*,void*,void*,double*,double*,void*,void*,void*);
void saiga_mpi_sum(uint64_t,const double*,double*);
void saiga_mpi_sum_fwd(uint64_t,uint64_t,const double*,const double*,double*,double*);
void*saiga_mpi_sum_aug(uint64_t,uint64_t,const double*,double*,double*,double*);
void saiga_mpi_sum_rev(uint64_t,uint64_t,const double*,double*,double*,double*,void*);
// Counters: native GEMM, native QR, native SVD, physical adjoint, sum,
// primitive fwd, augmented, reverse, largest replicated small-matrix entry count.
void saiga_mpi_counts(long long*out);
#ifdef __cplusplus
}
#endif
