#pragma once
// C ABI: complex buffers are interleaved double pairs, compact column major.
// The caller owns correctly sized live storage. Checked functions return 0 on
// success, nonzero on failure, and commit outputs only after all validation.
#ifdef __cplusplus
extern "C" {
#endif
const char* saiga_linalg_last_error(void);
int saiga_zmatmul_checked(int m,int n,int k,const void*a,const void*b,void*c);
int saiga_zqr_checked(int m,int n,const void*a,void*q,void*r);
int saiga_zsvd_checked(int m,int n,const void*a,void*u,double*s,void*vh);
int saiga_zmatmul_jvp_checked(int m,int n,int k,const void*a,const void*da,const void*b,const void*db,void*dc);
int saiga_zqr_q_jvp_checked(int m,int n,const void*q,const void*r,const void*da,void*dq);
int saiga_zsvd_jvp_checked(int m,int n,const void*u,const double*s,const void*vh,const void*da,void*du,double*ds,void*dvh);
// VJP results overwrite the supplied result buffers. Binding rules accumulate
// these contributions into input shadows, then consume output shadows.
int saiga_zmatmul_vjp_checked(int m,int n,int k,const void*a,const void*b,const void*gc,void*ga,void*gb);
int saiga_zqr_q_vjp_checked(int m,int n,const void*q,const void*r,const void*gq,void*ga);
int saiga_zsvd_vjp_checked(int m,int n,const void*u,const double*s,const void*vh,const void*gu,const double*gs,const void*gvh,void*ga);
// Primitive boundaries for the LLVM/Enzyme binding. Errors stop explicitly;
// use the checked interfaces for recoverable validation in foreign runtimes.
void saiga_zmatmul(int m,int n,int k,const void*a,const void*b,void*c);
void saiga_zqr_q(int m,int n,const void*a,void*q);
void saiga_zsvd(int m,int n,const void*a,void*u,double*s,void*vh);
#ifdef __cplusplus
}
#endif
