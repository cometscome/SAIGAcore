#pragma once
#include "linalg_c.h"
#ifdef __cplusplus
extern "C" {
#endif
void saiga_zmatmul_fwd(int,int,int,int,int,int,const void*,const void*,const void*,const void*,void*,void*);
void saiga_zqr_q_fwd(int,int,int,int,const void*,const void*,void*,void*);
void saiga_zsvd_fwd(int,int,int,int,const void*,const void*,void*,void*,double*,double*,void*,void*);
void*saiga_zmatmul_aug(int,int,int,int,int,int,const void*,void*,const void*,void*,void*,void*);
void*saiga_zqr_q_aug(int,int,int,int,const void*,void*,void*,void*);
void*saiga_zsvd_aug(int,int,int,int,const void*,void*,void*,void*,double*,double*,void*,void*);
void saiga_zmatmul_rev(int,int,int,int,int,int,const void*,void*,const void*,void*,void*,void*,void*);
void saiga_zqr_q_rev(int,int,int,int,const void*,void*,void*,void*,void*);
void saiga_zsvd_rev(int,int,int,int,const void*,void*,void*,void*,double*,double*,void*,void*,void*);
void saiga_linalg_rule_counts(long long*out); // fwd, augmented, reverse; process-local counters
#ifdef __cplusplus
}
#endif
