#include "saiga/linalg_c.h"
#include <complex>
#include <cmath>
using Z=std::complex<double>;
// An operator is supplied as two callbacks. No dense L*R is formed.
// This LLVM/Enzyme revision needs capture scalarization for partial activity:
// keep callback bodies visible by inlining (see README and recorded negative test).
#ifndef SAIGA_CALLBACK_INLINE
#define SAIGA_CALLBACK_INLINE __attribute__((always_inline))
#endif
struct FactorOperator {
  int m,k; const Z*left; const Z*right;
  SAIGA_CALLBACK_INLINE void apply(const Z*x,int cols,Z*y) const {
    Z tmp[256]{};
    saiga_zmatmul(k,cols,m,right,x,tmp);
    saiga_zmatmul(m,cols,k,left,tmp,y);
  }
  SAIGA_CALLBACK_INLINE void adjoint_apply(const Z*x,int cols,Z*y) const {
    Z lh[256]{},rh[256]{},tmp[256]{};
    for(int j=0;j<k;++j)for(int i=0;i<m;++i){
      lh[j+k*i]=std::conj(left[i+m*j]);
      rh[i+m*j]=std::conj(right[j+k*i]);
    }
    saiga_zmatmul(k,cols,m,lh,x,tmp);
    saiga_zmatmul(m,cols,k,rh,tmp,y);
  }
};
extern "C" void saiga_test_actions(int m,int k,const Z*left,const Z*right,const Z*x,const Z*y,Z*ax,Z*ahy){
  FactorOperator op{m,k,left,right};
  op.apply(x,2,ax);op.adjoint_apply(y,2,ahy);
}
extern "C" double saiga_matrix_free_loss(int m,int k,const Z*left,const Z*right,double seed){
  FactorOperator op{m,k,left,right};
  Z omega[256]{},y[256]{},q[256]{},ahq[256]{},small[256]{},ub[256]{},vh[256]{},u[256]{};
  double s[32]{};
  // Fixed complex sketch, replayed exactly in AD and finite differences.
  for(int i=0;i<m*k;++i)omega[i]=Z(std::sin(.37*(i+1)),std::cos(.23*(i+1)));
  op.apply(omega,k,y);
  saiga_zqr_q(m,k,y,q);
  op.adjoint_apply(q,k,ahq);
  for(int j=0;j<k;++j)for(int i=0;i<m;++i)small[j+k*i]=std::conj(ahq[i+m*j]);
  saiga_zsvd(k,m,small,ub,s,vh);
  saiga_zmatmul(m,k,k,q,ub,u);
  double loss=0;
  for(int j=0;j<m;++j)for(int i=0;i<m;++i){Z x{};
    for(int t=0;t<k-1;++t)x+=u[i+m*t]*std::sqrt(s[t])*vh[t+k*j];
    loss+=std::real(std::conj(Z(.1+.013*(i+m*j),-.07+.009*(i+m*j)))*x);
  }
  return seed*loss;
}
extern "C" double saiga_test_loss(int op,int m,int n,const Z*a,const Z*b,double seed){
  if(op==4)return saiga_matrix_free_loss(m,n,a,b,seed);
  Z q[256]{},u[256]{},v[256]{},c[256]{};double s[32]{};double loss=0;
  if(op==0){
    saiga_zmatmul(m,m,n,a,b,c);
    for(int i=0;i<m*m;++i)loss+=std::real(std::conj(Z(.1+.013*i,-.07+.009*i))*c[i]);
  }else if(op==1){
    saiga_zqr_q(m,n,a,q);
    for(int i=0;i<m*n;++i)loss+=std::real(std::conj(Z(.1+.013*i,-.07+.009*i))*q[i]);
  }else{
    int r=m<n?m:n;
    if(op==3){
      saiga_zqr_q(m,n,a,q);
      for(int j=0;j<n;++j)for(int i=0;i<n;++i){Z x{};for(int t=0;t<m;++t)x+=std::conj(q[t+m*i])*a[t+m*j];c[i+n*j]=x;}
      saiga_zsvd(n,n,c,u,s,v);
      for(int j=0;j<r;++j)for(int i=0;i<m;++i){Z x{};for(int t=0;t<n;++t)x+=q[i+m*t]*u[t+n*j];c[i+m*j]=x;}
      for(int i=0;i<m*r;++i)u[i]=c[i];
    }else saiga_zsvd(m,n,a,u,s,v);
    int k=r>1?r-1:1;
    for(int j=0;j<n;++j)for(int i=0;i<m;++i){Z x{};
      for(int t=0;t<k;++t)x+=u[i+m*t]*std::sqrt(s[t])*v[t+r*j];
      loss+=std::real(std::conj(Z(.1+.013*(i+m*j),-.07+.009*(i+m*j)))*x);
    }
  }
  return seed*loss;
}
extern "C" double __enzyme_fwddiff(void*,...);
extern "C" void __enzyme_autodiff(void*,...);
extern int enzyme_const,enzyme_dup;
extern "C" double saiga_test_forward(int op,int m,int n,const Z*a,const Z*da,const Z*b,const Z*db,double seed){
  return __enzyme_fwddiff((void*)saiga_test_loss,enzyme_const,op,enzyme_const,m,enzyme_const,n,
    enzyme_dup,a,da,enzyme_dup,b,db,enzyme_const,seed);
}
extern "C" void saiga_test_reverse(int op,int m,int n,const Z*a,Z*ga,const Z*b,Z*gb,double seed,int partial){
  if(partial==2)__enzyme_autodiff((void*)saiga_test_loss,enzyme_const,op,enzyme_const,m,enzyme_const,n,
    enzyme_const,a,enzyme_dup,b,gb,enzyme_const,seed);
  else if(partial==1)__enzyme_autodiff((void*)saiga_test_loss,enzyme_const,op,enzyme_const,m,enzyme_const,n,
    enzyme_dup,a,ga,enzyme_const,b,enzyme_const,seed);
  else __enzyme_autodiff((void*)saiga_test_loss,enzyme_const,op,enzyme_const,m,enzyme_const,n,
    enzyme_dup,a,ga,enzyme_dup,b,gb,enzyme_const,seed);
}
