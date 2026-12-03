#include "saiga/enzyme_abi.h"
#include <complex>
#include <vector>
#include <random>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <stdexcept>
using Z=std::complex<double>;
extern "C" void saiga_test_actions(int,int,const Z*,const Z*,const Z*,const Z*,Z*,Z*);
extern "C" double saiga_test_loss(int,int,int,const Z*,const Z*,double);
extern "C" double saiga_test_forward(int,int,int,const Z*,const Z*,const Z*,const Z*,double);
extern "C" void saiga_test_reverse(int,int,int,const Z*,Z*,const Z*,Z*,double,int);
void close(double a,double b,double tol=3e-7){double e=std::abs(a-b)/std::max({1.,std::abs(a),std::abs(b)});if(!std::isfinite(e)||e>tol)throw std::runtime_error("derivative mismatch: "+std::to_string(a)+" vs "+std::to_string(b));}
double inner(const std::vector<Z>&a,const std::vector<Z>&b){double s=0;for(size_t i=0;i<a.size();++i)s+=std::real(std::conj(a[i])*b[i]);return s;}
int main(){try{
  std::mt19937 rng(93);std::normal_distribution<double>d;int checks=0;double maxfd=0;
  for(int op=0;op<5;++op)for(int wide=0;wide<(op==2?2:1);++wide){
    int m=wide?3:5,n=wide?5:3;std::vector<Z>a(m*n),b(m*n),da(m*n),db(m*n);
    for(auto p:{&a,&b,&da,&db})for(auto&x:*p)x=Z(d(rng),d(rng));auto aa=a,bb=b;
    std::vector<Z>ga(a.size(),Z(.3,-.2)),gb(b.size(),Z(-.1,.4)),baseline_a=ga,baseline_b=gb;
    const double seed=-1.3;
    if(op==4){
      // Independent dense oracle: the rank-n fixture spans the entire sampled range.
      std::vector<Z>dense(m*m),u(m*m),v(m*m);std::vector<double>sv(m);
      for(int j=0;j<m;++j)for(int i=0;i<m;++i)for(int t=0;t<n;++t)dense[i+m*j]+=a[i+m*t]*b[t+n*j];
      if(saiga_zsvd_checked(m,m,dense.data(),u.data(),sv.data(),v.data()))throw std::runtime_error(saiga_linalg_last_error());
      std::vector<Z>x(m*2),y(m*2),ax(m*2),ahy(m*2),axref(m*2),ahyref(m*2);
      for(int i=0;i<m*2;++i){x[i]=Z(std::sin(.23*i),std::cos(.47*i));y[i]=Z(std::cos(.19*i),std::sin(.37*i));}
      saiga_test_actions(m,n,a.data(),b.data(),x.data(),y.data(),ax.data(),ahy.data());
      for(int j=0;j<2;++j)for(int i=0;i<m;++i)for(int t=0;t<m;++t){
        axref[i+m*j]+=dense[i+m*t]*x[t+m*j];
        ahyref[i+m*j]+=std::conj(dense[t+m*i])*y[t+m*j];
      }
      for(int i=0;i<m*2;++i){close(std::abs(ax[i]-axref[i]),0.,1e-12);close(std::abs(ahy[i]-ahyref[i]),0.,1e-12);}
      close(inner(y,ax),inner(ahy,x),1e-12);
      double oracle=0;
      for(int j=0;j<m;++j)for(int i=0;i<m;++i){Z x{};
        for(int t=0;t<n-1;++t)x+=u[i+m*t]*std::sqrt(sv[t])*v[t+m*j];
        oracle+=std::real(std::conj(Z(.1+.013*(i+m*j),-.07+.009*(i+m*j)))*x);
      }
      close(saiga_test_loss(op,m,n,a.data(),b.data(),seed),seed*oracle,2e-11);
    }
    double jvp=saiga_test_forward(op,m,n,a.data(),da.data(),b.data(),db.data(),seed);
    saiga_test_reverse(op,m,n,a.data(),ga.data(),b.data(),gb.data(),seed,0);
    auto grad_a=ga,grad_b=gb;for(size_t i=0;i<a.size();++i){grad_a[i]-=baseline_a[i];grad_b[i]-=baseline_b[i];}
    close(jvp,inner(grad_a,da)+inner(grad_b,db),2e-11);
    for(int field=0;field<2;++field)for(size_t i=0;i<a.size();++i)for(Z phase:{Z(1),Z(0,1)}){
      auto&x=field?b:a;Z old=x[i];double h=2e-6;x[i]=old+h*phase;double plus=saiga_test_loss(op,m,n,a.data(),b.data(),seed);
      x[i]=old-h*phase;double minus=saiga_test_loss(op,m,n,a.data(),b.data(),seed);x[i]=old;
      double fd=(plus-minus)/(2*h),actual=std::real(std::conj(field?grad_b[i]:grad_a[i])*phase);
      close(fd,actual);maxfd=std::max(maxfd,std::abs(fd-actual)/std::max({1.,std::abs(fd),std::abs(actual)}));++checks;
    }
    saiga_test_reverse(op,m,n,a.data(),ga.data(),b.data(),gb.data(),seed,0);
    for(size_t i=0;i<a.size();++i){close(std::abs(ga[i]-baseline_a[i]-2.*grad_a[i]),0.,1e-12);close(std::abs(gb[i]-baseline_b[i]-2.*grad_b[i]),0.,1e-12);}
    auto partial=baseline_a;auto frozen=b;saiga_test_reverse(op,m,n,a.data(),partial.data(),b.data(),gb.data(),seed,1);
    for(size_t i=0;i<a.size();++i)close(std::abs(partial[i]-baseline_a[i]-grad_a[i]),0.,1e-12);
    auto partial_b=baseline_b;
    saiga_test_reverse(op,m,n,a.data(),ga.data(),b.data(),partial_b.data(),seed,2);
    for(size_t i=0;i<b.size();++i)close(std::abs(partial_b[i]-baseline_b[i]-grad_b[i]),0.,1e-12);
    if(a!=aa||b!=bb||b!=frozen){
      for(size_t i=0;i<a.size();++i)if(a[i]!=aa[i]||b[i]!=bb[i])std::cerr<<"modified op="<<op<<" i="<<i<<" A "<<aa[i]<<" -> "<<a[i]<<" B "<<bb[i]<<" -> "<<b[i]<<" frozen "<<frozen[i]<<"\n";
      throw std::runtime_error("input modified");
    }
    std::fill(da.begin(),da.end(),Z{});std::fill(db.begin(),db.end(),Z{});
    close(saiga_test_forward(op,m,n,a.data(),da.data(),b.data(),db.data(),seed),0.,1e-13);
    std::cout<<"case "<<op<<" "<<m<<"x"<<n<<" passed\n";
  }
  // Owned saved operands survive caller mutation; overwritten output seed is consumed.
  std::vector<Z>a(6,Z(.7,.2)),b(6,Z(-.2,.3)),c(4),ga(6,Z(.4,-.1)),gb(6,Z(-.3,.2)),gc(4,Z(.2,.5));
  auto ba=ga,bb=gb;std::vector<Z>expecta(6),expectb(6);
  if(saiga_zmatmul_vjp_checked(2,2,3,a.data(),b.data(),gc.data(),expecta.data(),expectb.data()))throw std::runtime_error(saiga_linalg_last_error());
  void*t=saiga_zmatmul_aug(2,2,2,2,3,3,a.data(),ga.data(),b.data(),gb.data(),c.data(),gc.data());
  std::fill(a.begin(),a.end(),Z(91));std::fill(b.begin(),b.end(),Z(-52));std::fill(c.begin(),c.end(),Z(31));
  saiga_zmatmul_rev(2,2,2,2,3,3,a.data(),ga.data(),b.data(),gb.data(),c.data(),gc.data(),t);
  for(size_t i=0;i<6;++i){close(std::abs(ga[i]-ba[i]-expecta[i]),0.,1e-13);close(std::abs(gb[i]-bb[i]-expectb[i]),0.,1e-13);}
  for(auto x:gc)close(std::abs(x),0.,1e-13);
  for(int which=0;which<2;++which){
    int m=5,n=3;std::vector<Z>x(m*n),q(m*n),r(n*n),u(m*n),v(n*n),dx(m*n,Z(.4,-.2));
    std::vector<Z>gq(m*n),gu(m*n),gv(n*n),want(m*n);std::vector<double>s(n),gs(n,1.3);
    for(auto&z:x)z=Z(d(rng),d(rng));for(auto&z:gq)z=Z(d(rng),d(rng));
    auto baseline=dx;
    void*tape;
    if(!which){
      if(saiga_zqr_checked(m,n,x.data(),q.data(),r.data())||saiga_zqr_q_vjp_checked(m,n,q.data(),r.data(),gq.data(),want.data()))throw std::runtime_error(saiga_linalg_last_error());
      tape=saiga_zqr_q_aug(m,m,n,n,x.data(),dx.data(),q.data(),gq.data());
    }else{
      if(saiga_zsvd_checked(m,n,x.data(),u.data(),s.data(),v.data())||saiga_zsvd_vjp_checked(m,n,u.data(),s.data(),v.data(),gu.data(),gs.data(),gv.data(),want.data()))throw std::runtime_error(saiga_linalg_last_error());
      tape=saiga_zsvd_aug(m,m,n,n,x.data(),dx.data(),u.data(),gu.data(),s.data(),gs.data(),v.data(),gv.data());
    }
    for(auto*p:{&x,&q,&r,&u,&v})std::fill(p->begin(),p->end(),Z(77));std::fill(s.begin(),s.end(),77.);
    if(!which)saiga_zqr_q_rev(m,m,n,n,x.data(),dx.data(),q.data(),gq.data(),tape);
    else saiga_zsvd_rev(m,m,n,n,x.data(),dx.data(),u.data(),gu.data(),s.data(),gs.data(),v.data(),gv.data(),tape);
    for(size_t i=0;i<dx.size();++i)close(std::abs(dx[i]-baseline[i]-want[i]),0.,1e-12);
    if(!which){for(auto z:gq)close(std::abs(z),0.,1e-13);}
    else{for(auto z:gu)close(std::abs(z),0.,1e-13);for(auto z:gv)close(std::abs(z),0.,1e-13);for(auto z:gs)close(z,0.,1e-13);}
  }
  long long counts[3];saiga_linalg_rule_counts(counts);for(auto n:counts)if(n<=0)throw std::runtime_error("rule did not execute");
  std::cout<<"coordinate_checks "<<checks<<" max_fd_error "<<maxfd<<"\nrule_counts "<<counts[0]<<" "<<counts[1]<<" "<<counts[2]<<"\nCPP_PASS\n";
  return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
