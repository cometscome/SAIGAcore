#include "distributed.hpp"
#include <cstdint>
extern "C" {
int Csys2blacs_handle(MPI_Comm);void Cfree_blacs_system_handle(int);void Cblacs_gridinit(int*,const char*,int,int);void Cblacs_gridinfo(int,int*,int*,int*,int*);void Cblacs_gridexit(int);
void descinit_(int*,const int*,const int*,const int*,const int*,const int*,const int*,const int*,const int*,int*);
void pzgemm_(const char*,const char*,const int*,const int*,const int*,const sm::Z*,const sm::Z*,const int*,const int*,const int*,const sm::Z*,const int*,const int*,const int*,const sm::Z*,sm::Z*,const int*,const int*,const int*);
void pztranc_(const int*,const int*,const sm::Z*,const sm::Z*,const int*,const int*,const int*,const sm::Z*,sm::Z*,const int*,const int*,const int*);
void pztrsm_(const char*,const char*,const char*,const char*,const int*,const int*,const sm::Z*,const sm::Z*,const int*,const int*,const int*,sm::Z*,const int*,const int*,const int*);
void pzgeqrf_(const int*,const int*,sm::Z*,const int*,const int*,const int*,sm::Z*,sm::Z*,const int*,int*);
void pzungqr_(const int*,const int*,const int*,sm::Z*,const int*,const int*,const int*,const sm::Z*,sm::Z*,const int*,int*);
void pzgesvd_(const char*,const char*,const int*,const int*,sm::Z*,const int*,const int*,const int*,double*,sm::Z*,const int*,const int*,const int*,sm::Z*,const int*,const int*,const int*,sm::Z*,const int*,double*,int*);
}
namespace sm {
long long counts[9]{};
static int one=1;static Z zone=1,zzero=0;
void require(MPI_Comm c,bool ok,const char*s){int a=ok,b=0;MPI_Allreduce(&a,&b,1,MPI_INT,MPI_MIN,c);if(!b)throw std::invalid_argument(s);}
static void agreed(MPI_Comm c,const std::vector<int>&v){auto lo=v,hi=v;MPI_Allreduce(v.data(),lo.data(),v.size(),MPI_INT,MPI_MIN,c);MPI_Allreduce(v.data(),hi.data(),v.size(),MPI_INT,MPI_MAX,c);require(c,lo==hi,"rank-varying metadata");}
Grid::Grid(MPI_Comm c,int rows,int cols,int b){
 MPI_Comm_dup(c,&comm);MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&size);
 try { agreed(comm,{rows,cols,b});require(comm,rows>0&&cols>0&&rows<=size&&cols==size/rows&&rows*cols==size&&b>0,"invalid process grid/block"); } catch(...) { MPI_Comm_free(&comm); throw; }
 nr=rows;nc=cols;block=b;sys=Csys2blacs_handle(comm);ctx=sys;Cblacs_gridinit(&ctx,"R",nr,nc);Cblacs_gridinfo(ctx,&nr,&nc,&pr,&pc);
 require(comm,pr>=0&&pc>=0,"BLACS communicator mapping");
}
void Grid::close(){if(!open)return;require(comm,plans==0,"grid still has open plans");Cblacs_gridexit(ctx);Cfree_blacs_system_handle(sys);MPI_Comm_free(&comm);open=false;}
static int local(int n,int b,int p,int np){int blocks=n/b;return (blocks/np+(p<blocks%np))*b+((blocks%np==p)?n%b:0);}
Layout::Layout(std::shared_ptr<Grid>grid,int rows,int cols):g(grid),m(rows),n(cols){
 require(g->comm,g->open&&m>0&&n>0&&int64_t(m)*n<INT_MAX/2,"invalid matrix extent");
 lr=local(m,g->block,g->pr,g->nr);lc=local(n,g->block,g->pc,g->nc);
 require(g->comm,lr>0&&lc>0,"empty local matrices are unsupported; choose smaller blocks/grid");
 int zero=0,info=0;descinit_(d,&m,&n,&g->block,&g->block,&zero,&zero,&g->ctx,&lr,&info);require(g->comm,info==0,"invalid ScaLAPACK descriptor");
}
int Layout::row(int i)const{return (i/g->block*g->nr+g->pr)*g->block+i%g->block;}
int Layout::col(int j)const{return (j/g->block*g->nc+g->pc)*g->block+j%g->block;}
int Layout::index(int i,int j)const{int b=g->block;if((i/b)%g->nr!=g->pr||(j/b)%g->nc!=g->pc)return -1;return i/(b*g->nr)*b+i%b+lr*(j/(b*g->nc)*b+j%b);}
void finite(const Mat&a){bool ok=true;for(auto z:a.x)ok&=std::isfinite(z.real())&&std::isfinite(z.imag());require(a.l.g->comm,ok,"nonfinite distributed matrix");}
Mat adj(const Mat&a){++counts[3];Mat b(Layout(a.l.g,a.l.n,a.l.m));pztranc_(&b.l.m,&b.l.n,&zone,a.x.data(),&one,&one,a.l.d,&zzero,b.x.data(),&one,&one,b.l.d);return b;}
Mat mul(const Mat&a,const Mat&b){++counts[0];require(a.l.g->comm,a.l.g==b.l.g&&a.l.n==b.l.m,"matrix product layout mismatch");Mat c(Layout(a.l.g,a.l.m,b.l.n));pzgemm_("N","N",&c.l.m,&c.l.n,&a.l.n,&zone,a.x.data(),&one,&one,a.l.d,b.x.data(),&one,&one,b.l.d,&zzero,c.x.data(),&one,&one,c.l.d);return c;}
Mat add(Mat a,const Mat&b,double s){require(a.l.g->comm,a.l.g==b.l.g&&a.l.m==b.l.m&&a.l.n==b.l.n,"matrix sum layout mismatch");for(size_t i=0;i<a.x.size();++i)a.x[i]+=s*b.x[i];return a;}
Mat right_solve(Mat a,const Mat&r,bool h){pztrsm_("R","U",h?"C":"N","N",&a.l.m,&a.l.n,&zone,r.x.data(),&one,&one,r.l.d,a.x.data(),&one,&one,a.l.d);return a;}
std::vector<Z>small(const Mat&a){require(a.l.g->comm,a.l.m==a.l.n,"only square factor cores can be replicated");counts[8]=std::max(counts[8],(long long)a.l.m*a.l.n);std::vector<Z>x(size_t(a.l.m)*a.l.n);
 for(int j=0;j<a.l.lc;++j)for(int i=0;i<a.l.lr;++i)x[a.l.row(i)+a.l.m*a.l.col(j)]=a.x[i+a.l.lr*j];
 MPI_Allreduce(MPI_IN_PLACE,x.data(),2*x.size(),MPI_DOUBLE,MPI_SUM,a.l.g->comm);return x;}
Mat from_small(Layout l,const std::vector<Z>&x){Mat a(l);for(int j=0;j<l.lc;++j)for(int i=0;i<l.lr;++i)a.x[i+l.lr*j]=x[l.row(i)+l.m*l.col(j)];return a;}
static int workspace(const Mat&a,Z q){require(a.l.g->comm,std::isfinite(q.real())&&q.real()>=1&&q.real()<INT_MAX,"ScaLAPACK workspace/LP64 ABI");return int(q.real());}
void qr(const Mat&a,Mat&q,Mat&r){++counts[1];require(a.l.g->comm,a.l.m>=a.l.n,"QR requires tall matrix");q=a;int lwork=-1,info=0;Z query;std::vector<Z>tau(a.l.n);
 pzgeqrf_(&q.l.m,&q.l.n,q.x.data(),&one,&one,q.l.d,tau.data(),&query,&lwork,&info);require(a.l.g->comm,info==0,"PZGEQRF query failed");lwork=workspace(a,query);std::vector<Z>w(lwork);
 pzgeqrf_(&q.l.m,&q.l.n,q.x.data(),&one,&one,q.l.d,tau.data(),w.data(),&lwork,&info);require(a.l.g->comm,info==0,"PZGEQRF failed");
 for(int j=0;j<r.l.lc;++j)for(int i=0;i<r.l.lr;++i){int gi=r.l.row(i),gj=r.l.col(j);r.x[i+r.l.lr*j]=gi<=gj?q.x[q.l.index(gi,gj)]:Z{};}
 lwork=-1;pzungqr_(&q.l.m,&q.l.n,&q.l.n,q.x.data(),&one,&one,q.l.d,tau.data(),&query,&lwork,&info);require(a.l.g->comm,info==0,"PZUNGQR query failed");lwork=workspace(a,query);w.resize(lwork);
 pzungqr_(&q.l.m,&q.l.n,&q.l.n,q.x.data(),&one,&one,q.l.d,tau.data(),w.data(),&lwork,&info);require(a.l.g->comm,info==0,"PZUNGQR failed");finite(q);finite(r);
}
void svd(const Mat&a,Mat&u,std::vector<double>&s,Mat&v){++counts[2];Mat x=a;int lwork=-1,info=0;Z query;std::vector<double>rw(1+4*std::max(a.l.m,a.l.n));
 pzgesvd_("V","V",&x.l.m,&x.l.n,x.x.data(),&one,&one,x.l.d,s.data(),u.x.data(),&one,&one,u.l.d,v.x.data(),&one,&one,v.l.d,&query,&lwork,rw.data(),&info);require(a.l.g->comm,info==0,"PZGESVD query failed");lwork=workspace(a,query);std::vector<Z>w(lwork);
 pzgesvd_("V","V",&x.l.m,&x.l.n,x.x.data(),&one,&one,x.l.d,s.data(),u.x.data(),&one,&one,u.l.d,v.x.data(),&one,&one,v.l.d,w.data(),&lwork,rw.data(),&info);require(a.l.g->comm,info==0,"PZGESVD failed");finite(u);finite(v);
}
static void orthogonal(const Mat&q){auto h=small(mul(adj(q),q));bool ok=true;for(int j=0;j<q.l.n;++j)for(int i=0;i<q.l.n;++i)ok&=std::abs(h[i+q.l.n*j]-Z(i==j))<1e-8;require(q.l.g->comm,ok,"nonorthogonal factors");}
static void qr_domain(const Mat&q,const Mat&r){finite(q);finite(r);orthogonal(q);auto rr=small(r);double scale=0;for(auto z:rr)scale=std::max(scale,std::abs(z));bool ok=scale>0;
 for(int j=0;j<r.l.n;++j){ok&=std::abs(rr[j+r.l.n*j])>1e-10*scale;ok&=std::abs(rr[j+r.l.n*j].imag())<=1e-8*scale;}
 require(q.l.g->comm,ok,"QR full rank/real diagonal required");}
Mat qr_jvp(const Mat&q,const Mat&r,const Mat&da){qr_domain(q,r);Mat m=right_solve(da,r,false),h=mul(adj(q),m);auto hh=small(h);int n=r.l.n;std::vector<Z>o(n*n);
 for(int j=0;j<n;++j){o[j+n*j]=Z(0,hh[j+n*j].imag());for(int i=j+1;i<n;++i){o[i+n*j]=hh[i+n*j];o[j+n*i]=-std::conj(hh[i+n*j]);}}
 return add(m,mul(q,add(from_small(h.l,o),h,-1)));
}
Mat qr_vjp(const Mat&q,const Mat&r,const Mat&gq){qr_domain(q,r);auto go=mul(adj(q),gq);auto gg=small(go),gh=gg;int n=r.l.n;for(auto&z:gh)z=-z;
 for(int j=0;j<n;++j){gh[j+n*j]+=Z(0,gg[j+n*j].imag());for(int i=j+1;i<n;++i)gh[i+n*j]+=gg[i+n*j]-std::conj(gg[j+n*i]);}
 return right_solve(add(gq,mul(q,from_small(go.l,gh))),r,true);
}
static void svd_domain(const Mat&u,const std::vector<double>&s,const Mat&vh){finite(u);finite(vh);orthogonal(u);orthogonal(adj(vh));bool ok=s.size()==size_t(u.l.n)&&s[0]>0&&std::isfinite(s[0]);
 for(size_t i=0;i<s.size();++i){ok&=std::isfinite(s[i])&&s[i]/s[0]>1e-10;if(i)ok&=s[i]<=s[i-1];for(size_t j=0;j<i;++j)ok&=std::abs(std::pow(s[i]/s[0],2)-std::pow(s[j]/s[0],2))>1e-9;}
 require(u.l.g->comm,ok,"SVD positive simple separated spectrum required");}
static Mat divide(Mat a,const std::vector<double>&s){for(int j=0;j<a.l.lc;++j)for(int i=0;i<a.l.lr;++i)a.x[i+a.l.lr*j]/=s[a.l.col(j)];return a;}
SvdD svd_jvp(const Mat&u,const std::vector<double>&s,const Mat&vh,const Mat&da){svd_domain(u,s,vh);auto v=adj(vh),dav=mul(da,v),h=mul(adj(u),dav);auto hh=small(h);int r=u.l.n;std::vector<Z>ou(r*r),ov(r*r);std::vector<double>ds(r);
 for(int i=0;i<r;++i){ds[i]=hh[i+r*i].real();ou[i+r*i]=Z(0,hh[i+r*i].imag()/s[i]);for(int j=0;j<r;++j)if(i!=j){double si=s[i]/s[0],sj=s[j]/s[0],den=sj*sj-si*si;ou[i+r*j]=(sj*hh[i+r*j]+si*std::conj(hh[j+r*i]))/den/s[0];ov[i+r*j]=(si*hh[i+r*j]+sj*std::conj(hh[j+r*i]))/den/s[0];}}
 auto du=add(mul(u,from_small(h.l,ou)),divide(add(dav,mul(u,h),-1),s));auto dv=add(mul(v,from_small(h.l,ov)),divide(add(mul(adj(da),u),mul(v,adj(h)),-1),s));return {du,ds,adj(dv)};
}
Mat svd_vjp(const Mat&u,const std::vector<double>&s,const Mat&vh,const Mat&gu,const std::vector<double>&gs,const Mat&gvh){svd_domain(u,s,vh);auto v=adj(vh),gv=adj(gvh),guu=mul(adj(u),gu),gvv=mul(adj(v),gv);auto uu=small(guu),vv=small(gvv);int r=u.l.n;double scale=1;for(auto z:uu)scale=std::max(scale,std::abs(z));for(auto z:vv)scale=std::max(scale,std::abs(z));bool ok=true;for(int i=0;i<r;++i)ok&=std::abs((uu[i+r*i]+vv[i+r*i]).imag())<1e-8*scale;require(u.l.g->comm,ok,"SVD cotangent depends on factor phase");
 auto zu=divide(gu,s),zv=divide(gv,s),ga=add(mul(zu,vh),mul(u,adj(zv)));auto gh=small(add(mul(adj(u),zu),mul(adj(zv),v)));for(auto&z:gh)z=-z;
 for(int i=0;i<r;++i){gh[i+r*i]+=Z(gs[i],uu[i+r*i].imag()/s[i]);for(int j=0;j<r;++j)if(i!=j){double si=s[i]/s[0],sj=s[j]/s[0],den=sj*sj-si*si;gh[i+r*j]+=(sj*uu[i+r*j]+si*vv[i+r*j])/den/s[0];gh[j+r*i]+=std::conj((si*uu[i+r*j]+sj*vv[i+r*j])/den/s[0]);}}
 return add(ga,mul(mul(u,from_small(guu.l,gh)),vh));
}
}
