#include "saiga/linalg.hpp"
#include "saiga/linalg_c.h"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string>
using namespace saiga::linalg;
using Z=Complex;
static_assert(sizeof(Z)==2*sizeof(double));
static_assert(alignof(Z)==alignof(double));
extern "C" {
void cblas_zgemm(int,int,int,int,int,int,const void*,const void*,int,const void*,int,const void*,void*,int);
void zgeqrf_(const int*,const int*,Z*,const int*,Z*,Z*,const int*,int*);
void zungqr_(const int*,const int*,const int*,Z*,const int*,const Z*,Z*,const int*,int*);
void zgesvd_(const char*,const char*,const int*,const int*,Z*,const int*,double*,Z*,const int*,Z*,const int*,Z*,const int*,double*,int*,std::size_t,std::size_t);
}
namespace {
thread_local std::string error;
void need(bool b,const char*s){if(!b)throw std::invalid_argument(s);}
template<class F> int attempt(F f){try{f();error.clear();return 0;}catch(const std::exception&e){error=e.what();return 1;}catch(...){error="unknown native failure";return 2;}}
std::size_t count(int m,int n){need(m>0&&n>0,"positive extents required");need(std::size_t(m)<=SIZE_MAX/std::size_t(n)/sizeof(Z),"extent overflow");return std::size_t(m)*n;}
struct Span {const void*p;std::size_t bytes;};
Span span(const void*p,std::size_t n,std::size_t item=sizeof(Z)){need(p,"null buffer");need(n<=SIZE_MAX/item,"size overflow");std::size_t bytes=n*item;need(reinterpret_cast<uintptr_t>(p)<=UINTPTR_MAX-bytes,"address overflow");return {p,bytes};}
bool overlaps(Span a,Span b){auto x=reinterpret_cast<uintptr_t>(a.p),y=reinterpret_cast<uintptr_t>(b.p);return x<y+b.bytes&&y<x+a.bytes;}
void outputs(std::initializer_list<Span>out,std::initializer_list<Span>in){for(auto a:out){for(auto b:in)need(!overlaps(a,b),"output aliases input");}
  for(auto i=out.begin();i!=out.end();++i)for(auto j=i+1;j!=out.end();++j)need(!overlaps(*i,*j),"outputs overlap");}
void finite(const void*p,std::size_t n){need(p,"null buffer");auto x=static_cast<const Z*>(p);for(std::size_t i=0;i<n;++i)need(std::isfinite(x[i].real())&&std::isfinite(x[i].imag()),"nonfinite input/output");}
View view(const void*p,int m,int n){finite(p,count(m,n));return {static_cast<const Z*>(p),m,n};}
void copy(const Matrix&a,void*out){std::copy(a.data.begin(),a.data.end(),static_cast<Z*>(out));}
void lapack(int info){if(info)throw std::runtime_error("LAPACK info="+std::to_string(info));}
int workspace(Z q){need(std::isfinite(q.real())&&q.real()>=1&&q.real()<=std::numeric_limits<int>::max(),"invalid LAPACK workspace/ABI");return int(q.real());}
std::vector<double> values(const double*s,int r){need(s,"null singular values");return {s,s+r};}
void fatal(int code){if(code){std::fprintf(stderr,"SAIGA complex linalg: %s\n",error.c_str());std::abort();}}
}
extern "C" const char*saiga_linalg_last_error(){return error.c_str();}
extern "C" int saiga_zmatmul_checked(int m,int n,int k,const void*a,const void*b,void*c){return attempt([&]{
  auto na=count(m,k),nb=count(k,n),nc=count(m,n);outputs({span(c,nc)},{span(a,na),span(b,nb)});finite(a,na);finite(b,nb);
  Matrix out(m,n);Z one=1,zero=0;cblas_zgemm(102,111,111,m,n,k,&one,a,m,b,k,&zero,out.data.data(),m);finite(out.data.data(),nc);copy(out,c);
});}
extern "C" int saiga_zqr_checked(int m,int n,const void*a,void*q,void*r){return attempt([&]{
  need(m>=n,"thin QR requires rows >= columns");auto na=count(m,n),nr=count(n,n);outputs({span(q,na),span(r,nr)},{span(a,na)});finite(a,na);
  Matrix Q(m,n),R(n,n);std::copy_n(static_cast<const Z*>(a),na,Q.data.begin());std::vector<Z>tau(n);int info=0,lwork=-1;Z query;
  zgeqrf_(&m,&n,Q.data.data(),&m,tau.data(),&query,&lwork,&info);lapack(info);lwork=workspace(query);std::vector<Z>work(lwork);
  zgeqrf_(&m,&n,Q.data.data(),&m,tau.data(),work.data(),&lwork,&info);lapack(info);
  for(int j=0;j<n;++j)for(int i=0;i<=j;++i)R(i,j)=Q(i,j);
  lwork=-1;zungqr_(&m,&n,&n,Q.data.data(),&m,tau.data(),&query,&lwork,&info);lapack(info);lwork=workspace(query);work.resize(lwork);
  zungqr_(&m,&n,&n,Q.data.data(),&m,tau.data(),work.data(),&lwork,&info);lapack(info);
  finite(Q.data.data(),na);finite(R.data.data(),nr);copy(Q,q);copy(R,r);
});}
extern "C" int saiga_zsvd_checked(int m,int n,const void*a,void*u,double*s,void*vh){return attempt([&]{
  auto na=count(m,n);int r=std::min(m,n);auto nu=count(m,r),nv=count(r,n);
  outputs({span(u,nu),span(s,r,sizeof(double)),span(vh,nv)},{span(a,na)});finite(a,na);
  Matrix A(m,n),U(m,r),Vh(r,n);std::copy_n(static_cast<const Z*>(a),na,A.data.begin());std::vector<double>S(r),rwork(5*std::size_t(r));
  int info=0,lwork=-1;Z query;char job='S';
  zgesvd_(&job,&job,&m,&n,A.data.data(),&m,S.data(),U.data.data(),&m,Vh.data.data(),&r,&query,&lwork,rwork.data(),&info,1,1);
  lapack(info);lwork=workspace(query);std::vector<Z>work(lwork);
  zgesvd_(&job,&job,&m,&n,A.data.data(),&m,S.data(),U.data.data(),&m,Vh.data.data(),&r,work.data(),&lwork,rwork.data(),&info,1,1);lapack(info);
  finite(U.data.data(),nu);finite(Vh.data.data(),nv);for(auto x:S)need(std::isfinite(x),"nonfinite SVD values");copy(U,u);copy(Vh,vh);std::copy(S.begin(),S.end(),s);
});}
extern "C" int saiga_zmatmul_jvp_checked(int m,int n,int k,const void*a,const void*da,const void*b,const void*db,void*dc){return attempt([&]{
  auto na=count(m,k),nb=count(k,n),nc=count(m,n);outputs({span(dc,nc)},{span(a,na),span(da,na),span(b,nb),span(db,nb)});
  auto out=matmul_jvp(view(a,m,k),view(da,m,k),view(b,k,n),view(db,k,n));copy(out,dc);
});}
extern "C" int saiga_zqr_q_jvp_checked(int m,int n,const void*q,const void*r,const void*da,void*dq){return attempt([&]{
  auto na=count(m,n),nr=count(n,n);outputs({span(dq,na)},{span(q,na),span(r,nr),span(da,na)});
  copy(qr_q_jvp(view(q,m,n),view(r,n,n),view(da,m,n)),dq);
});}
extern "C" int saiga_zsvd_jvp_checked(int m,int n,const void*u,const double*s,const void*vh,const void*da,void*du,double*ds,void*dvh){return attempt([&]{
  int r=std::min(m,n);auto na=count(m,n),nu=count(m,r),nv=count(r,n);
  outputs({span(du,nu),span(ds,r,sizeof(double)),span(dvh,nv)},{span(u,nu),span(s,r,sizeof(double)),span(vh,nv),span(da,na)});
  auto d=svd_jvp(view(u,m,r),values(s,r),view(vh,r,n),view(da,m,n));copy(d.u,du);copy(d.vh,dvh);std::copy(d.s.begin(),d.s.end(),ds);
});}
extern "C" int saiga_zmatmul_vjp_checked(int m,int n,int k,const void*a,const void*b,const void*gc,void*ga,void*gb){return attempt([&]{
  auto na=count(m,k),nb=count(k,n),nc=count(m,n);outputs({span(ga,na),span(gb,nb)},{span(a,na),span(b,nb),span(gc,nc)});
  auto d=matmul_vjp(view(a,m,k),view(b,k,n),view(gc,m,n));copy(d.a,ga);copy(d.b,gb);
});}
extern "C" int saiga_zqr_q_vjp_checked(int m,int n,const void*q,const void*r,const void*gq,void*ga){return attempt([&]{
  auto na=count(m,n),nr=count(n,n);outputs({span(ga,na)},{span(q,na),span(r,nr),span(gq,na)});
  copy(qr_q_vjp(view(q,m,n),view(r,n,n),view(gq,m,n)),ga);
});}
extern "C" int saiga_zsvd_vjp_checked(int m,int n,const void*u,const double*s,const void*vh,const void*gu,const double*gs,const void*gvh,void*ga){return attempt([&]{
  int r=std::min(m,n);auto na=count(m,n),nu=count(m,r),nv=count(r,n);
  outputs({span(ga,na)},{span(u,nu),span(s,r,sizeof(double)),span(vh,nv),span(gu,nu),span(gs,r,sizeof(double)),span(gvh,nv)});
  copy(svd_vjp(view(u,m,r),values(s,r),view(vh,r,n),view(gu,m,r),values(gs,r),view(gvh,r,n)),ga);
});}
extern "C" void saiga_zmatmul(int m,int n,int k,const void*a,const void*b,void*c){fatal(saiga_zmatmul_checked(m,n,k,a,b,c));}
extern "C" void saiga_zqr_q(int m,int n,const void*a,void*q){Matrix r(n,n);fatal(saiga_zqr_checked(m,n,a,q,r.data.data()));}
extern "C" void saiga_zsvd(int m,int n,const void*a,void*u,double*s,void*vh){fatal(saiga_zsvd_checked(m,n,a,u,s,vh));}
