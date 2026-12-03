#include "saiga/enzyme_abi.h"
#include "saiga/linalg.hpp"
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
using Z=saiga::linalg::Complex;
namespace {
std::atomic<long long> counters[3]{};
void need(bool ok,const char*why){if(!ok){std::fprintf(stderr,"SAIGA Enzyme boundary: %s\n",why);std::abort();}}
void check(int code){need(code==0,saiga_linalg_last_error());}
std::size_t nn(int m,int n){need(m>0&&n>0,"positive extents required");need(std::size_t(m)<=SIZE_MAX/std::size_t(n)/sizeof(Z),"extent overflow");return std::size_t(m)*n;}
struct Buffer{const void*p;void*d;std::size_t bytes;bool output;};
bool overlap(const void*a,std::size_t n,const void*b,std::size_t k){auto x=(uintptr_t)a,y=(uintptr_t)b;return x<y+k&&y<x+n;}
void guard(std::initializer_list<Buffer>bs,bool reverse){
  for(auto a:bs){need(a.p&&a.d,"non-null numerical storage required");need((uintptr_t)a.p<=UINTPTR_MAX-a.bytes&&(uintptr_t)a.d<=UINTPTR_MAX-a.bytes,"address overflow");
    bool inactive=reverse&&a.p==a.d;need(!a.output||!inactive,"output shadow must be active");
    for(auto b:bs){if(a.output&&a.p!=b.p)need(!overlap(a.p,a.bytes,b.p,b.bytes),"primal output overlap");
      if(!inactive)need(!overlap(a.d,a.bytes,b.p,b.bytes),"active shadow aliases primal");}
  }
  for(auto i=bs.begin();i!=bs.end();++i)for(auto j=i+1;j!=bs.end();++j){
    need(!(i->output||j->output)||!overlap(i->p,i->bytes,j->p,j->bytes),"primal output overlap");
    if(!(reverse&&i->p==i->d)&&!(reverse&&j->p==j->d))need(!overlap(i->d,i->bytes,j->d,j->bytes),"shadows overlap");}
}
Buffer zbuf(const void*p,void*d,std::size_t n,bool output=false){return {p,d,n*sizeof(Z),output};}
Buffer dbuf(const void*p,void*d,std::size_t n,bool output=false){return {p,d,n*sizeof(double),output};}
std::vector<Z> snapshot(const void*p,std::size_t n){auto z=static_cast<const Z*>(p);return {z,z+n};}
void copy(const std::vector<Z>&v,void*p){std::copy(v.begin(),v.end(),static_cast<Z*>(p));}
void add(const std::vector<Z>&v,void*p){auto z=static_cast<Z*>(p);for(std::size_t i=0;i<v.size();++i)z[i]+=v[i];}
void clear(void*p,std::size_t n){std::fill_n(static_cast<Z*>(p),n,Z{});}
struct ProductTape{int m,n,k;bool active_a,active_b;std::vector<Z>a,b;};
struct QrTape{int m,n;bool active;std::vector<Z>q,r;};
struct SvdTape{int m,n;bool active;std::vector<Z>u,vh;std::vector<double>s;};
}
extern "C" void saiga_linalg_rule_counts(long long*out){for(int i=0;i<3;++i)out[i]=counters[i];}
extern "C" void saiga_zmatmul_fwd(int m,int,int n,int,int k,int,const void*a,const void*da,const void*b,const void*db,void*c,void*dc){
  ++counters[0];auto na=nn(m,k),nb=nn(k,n),nc=nn(m,n);guard({zbuf(a,const_cast<void*>(da),na),zbuf(b,const_cast<void*>(db),nb),zbuf(c,dc,nc,true)},false);
  std::vector<Z>p(nc),d(nc);check(saiga_zmatmul_checked(m,n,k,a,b,p.data()));check(saiga_zmatmul_jvp_checked(m,n,k,a,da,b,db,d.data()));copy(p,c);copy(d,dc);
}
extern "C" void saiga_zqr_q_fwd(int m,int,int n,int,const void*a,const void*da,void*q,void*dq){
  ++counters[0];auto na=nn(m,n);guard({zbuf(a,const_cast<void*>(da),na),zbuf(q,dq,na,true)},false);
  std::vector<Z>p(na),r(nn(n,n)),d(na);check(saiga_zqr_checked(m,n,a,p.data(),r.data()));check(saiga_zqr_q_jvp_checked(m,n,p.data(),r.data(),da,d.data()));copy(p,q);copy(d,dq);
}
extern "C" void saiga_zsvd_fwd(int m,int,int n,int,const void*a,const void*da,void*u,void*du,double*s,double*ds,void*vh,void*dvh){
  ++counters[0];int r=std::min(m,n);auto na=nn(m,n),nu=nn(m,r),nv=nn(r,n);
  guard({zbuf(a,const_cast<void*>(da),na),zbuf(u,du,nu,true),dbuf(s,ds,r,true),zbuf(vh,dvh,nv,true)},false);
  std::vector<Z>U(nu),V(nv),dU(nu),dV(nv);std::vector<double>S(r),dS(r);
  check(saiga_zsvd_checked(m,n,a,U.data(),S.data(),V.data()));check(saiga_zsvd_jvp_checked(m,n,U.data(),S.data(),V.data(),da,dU.data(),dS.data(),dV.data()));
  copy(U,u);copy(V,vh);copy(dU,du);copy(dV,dvh);std::copy(S.begin(),S.end(),s);std::copy(dS.begin(),dS.end(),ds);
}
extern "C" void*saiga_zmatmul_aug(int m,int,int n,int,int k,int,const void*a,void*da,const void*b,void*db,void*c,void*dc){
  ++counters[1];auto na=nn(m,k),nb=nn(k,n),nc=nn(m,n);guard({zbuf(a,da,na),zbuf(b,db,nb),zbuf(c,dc,nc,true)},true);
  auto t=std::make_unique<ProductTape>(ProductTape{m,n,k,a!=da,b!=db,snapshot(a,na),snapshot(b,nb)});
  check(saiga_zmatmul_checked(m,n,k,a,b,c));return t.release();
}
extern "C" void saiga_zmatmul_rev(int,int,int,int,int,int,const void*,void*da,const void*,void*db,void*,void*dc,void*tape){
  ++counters[2];std::unique_ptr<ProductTape>t(static_cast<ProductTape*>(tape));std::vector<Z>ga(nn(t->m,t->k)),gb(nn(t->k,t->n));
  check(saiga_zmatmul_vjp_checked(t->m,t->n,t->k,t->a.data(),t->b.data(),dc,ga.data(),gb.data()));
  if(t->active_a)add(ga,da);
  if(t->active_b)add(gb,db);
  clear(dc,nn(t->m,t->n));
}
extern "C" void*saiga_zqr_q_aug(int m,int,int n,int,const void*a,void*da,void*q,void*dq){
  ++counters[1];auto na=nn(m,n);guard({zbuf(a,da,na),zbuf(q,dq,na,true)},true);
  auto t=std::make_unique<QrTape>(QrTape{m,n,a!=da,std::vector<Z>(na),std::vector<Z>(nn(n,n))});
  check(saiga_zqr_checked(m,n,a,t->q.data(),t->r.data()));
  std::vector<Z>zero(na),out(na);check(saiga_zqr_q_jvp_checked(m,n,t->q.data(),t->r.data(),zero.data(),out.data()));copy(t->q,q);return t.release();
}
extern "C" void saiga_zqr_q_rev(int,int,int,int,const void*,void*da,void*,void*dq,void*tape){
  ++counters[2];std::unique_ptr<QrTape>t(static_cast<QrTape*>(tape));std::vector<Z>ga(nn(t->m,t->n));
  check(saiga_zqr_q_vjp_checked(t->m,t->n,t->q.data(),t->r.data(),dq,ga.data()));if(t->active)add(ga,da);
  clear(dq,ga.size());
}
extern "C" void*saiga_zsvd_aug(int m,int,int n,int,const void*a,void*da,void*u,void*du,double*s,double*ds,void*vh,void*dvh){
  ++counters[1];int r=std::min(m,n);auto na=nn(m,n),nu=nn(m,r),nv=nn(r,n);guard({zbuf(a,da,na),zbuf(u,du,nu,true),dbuf(s,ds,r,true),zbuf(vh,dvh,nv,true)},true);
  auto t=std::make_unique<SvdTape>(SvdTape{m,n,a!=da,std::vector<Z>(nu),std::vector<Z>(nv),std::vector<double>(r)});
  check(saiga_zsvd_checked(m,n,a,t->u.data(),t->s.data(),t->vh.data()));
  std::vector<Z>zero(na),dU(nu),dV(nv);std::vector<double>dS(r);
  check(saiga_zsvd_jvp_checked(m,n,t->u.data(),t->s.data(),t->vh.data(),zero.data(),dU.data(),dS.data(),dV.data()));
  copy(t->u,u);copy(t->vh,vh);std::copy(t->s.begin(),t->s.end(),s);return t.release();
}
extern "C" void saiga_zsvd_rev(int,int,int,int,const void*,void*da,void*,void*du,double*,double*ds,void*,void*dvh,void*tape){
  ++counters[2];std::unique_ptr<SvdTape>t(static_cast<SvdTape*>(tape));std::vector<Z>ga(nn(t->m,t->n));
  check(saiga_zsvd_vjp_checked(t->m,t->n,t->u.data(),t->s.data(),t->vh.data(),du,ds,dvh,ga.data()));
  if(t->active)add(ga,da);
  clear(du,t->u.size());clear(dvh,t->vh.size());std::fill_n(ds,t->s.size(),0.);
}
