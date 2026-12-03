#include "distributed.hpp"
#include "saiga_mpi.h"
#include <map>
#include <string>
#include <cstdio>
#include <cstring>
using namespace sm;
namespace {
thread_local std::string error;
bool owns_mpi=false;
uint64_t next_id=1;
std::map<uint64_t,std::shared_ptr<Grid>>grids;
struct Plan {
 std::shared_ptr<Grid>g;int kind,m,n,k,r,leases=0;bool open=true;Layout a,u;std::unique_ptr<Layout>b,v;std::vector<Z>fixed_rhs;
 Plan(std::shared_ptr<Grid>g,int op,int m,int n,int k):g(g),kind(op),m(m),n(n),k(k),r(std::min(m,n)),a(g,m,op==1?k:n),u(g,op==4?n:m,op==1?n:op==3?r:op==4?m:n){
  if(op==1)b=std::make_unique<Layout>(g,k,n);
  if(op==3)v=std::make_unique<Layout>(g,r,n);
  ++g->plans;
 }
 void check(){if(!open||!g->open)throw std::invalid_argument("closed operation/grid");}
};
std::map<uint64_t,std::shared_ptr<Plan>>plans;
struct State {std::shared_ptr<Plan>p;Mat a,b,u,v;std::vector<double>s;
 State(std::shared_ptr<Plan>p,const void*aa,const void*bb):p(p),a(p->a,aa),b(p->b?*p->b:Layout(p->g,p->r,p->r)),u(p->u),v(p->v?*p->v:Layout(p->g,p->r,p->r)),s(p->r){if(p->b)std::copy_n((const Z*)bb,b.x.size(),b.x.begin());}
};
struct Tape {std::shared_ptr<State>state;bool aa,ab;void*ptr[5];};
std::map<uint64_t,std::unique_ptr<Tape>>tapes;
std::shared_ptr<Plan>get(uint64_t h){auto p=plans.at(h);p->check();return p;}
struct Span {const void*p;size_t bytes;};
Span zspan(const void*p,int n){return {p,size_t(n)*sizeof(Z)};}
bool overlap(Span a,Span b){auto x=(uintptr_t)a.p,y=(uintptr_t)b.p;return x<y+b.bytes&&y<x+a.bytes;}
void spans(std::shared_ptr<Plan>p,const std::vector<Span>&in,const std::vector<Span>&out){bool ok=true;for(auto list:{in,out})for(auto a:list)ok&=a.p&&(uintptr_t)a.p<=UINTPTR_MAX-a.bytes;
 for(size_t i=0;i<out.size();++i){for(auto b:in)ok&=!overlap(out[i],b);for(size_t j=0;j<i;++j)ok&=!overlap(out[i],out[j]);}require(p->g->comm,ok,"invalid/overlapping buffers");}
void uniform(std::shared_ptr<Plan>p,bool a,bool b){int v[2]{a,b},lo[2],hi[2];MPI_Allreduce(v,lo,2,MPI_INT,MPI_MIN,p->g->comm);MPI_Allreduce(v,hi,2,MPI_INT,MPI_MAX,p->g->comm);require(p->g->comm,lo[0]==hi[0]&&lo[1]==hi[1],"rank-varying activity");}
std::vector<Span>inputs(std::shared_ptr<Plan>p,const void*a,const void*b){std::vector<Span>x{zspan(a,p->a.size())};if(p->b)x.push_back(zspan(b,p->b->size()));return x;}
std::vector<Span>outputs(std::shared_ptr<Plan>p,void*u,double*s,void*v){std::vector<Span>x{zspan(u,p->u.size())};if(p->v){x.push_back({s,size_t(p->r)*sizeof(double)});x.push_back(zspan(v,p->v->size()));}return x;}
void shadow_guard(std::shared_ptr<Plan>p,const void*a,void*da,bool aa,const void*b,void*db,bool ab,void*u,void*du,double*s,double*ds,void*v,void*dv){
 auto pr=inputs(p,a,b),out=outputs(p,u,s,v);spans(p,pr,out);pr.insert(pr.end(),out.begin(),out.end());auto shadows=outputs(p,du,ds,dv);if(aa)shadows.push_back(zspan(da,p->a.size()));if(p->b&&ab)shadows.push_back(zspan(db,p->b->size()));spans(p,pr,shadows);uniform(p,aa,p->b&&ab);
}
void primal(State&t){finite(t.a);switch(t.p->kind){case 1:finite(t.b);t.u=mul(t.a,t.b);break;case 2:qr(t.a,t.u,t.v);break;case 3:svd(t.a,t.u,t.s,t.v);break;case 4:t.u=adj(t.a);break;}finite(t.u);}
void commit(const State&t,void*u,double*s,void*v){std::copy(t.u.x.begin(),t.u.x.end(),(Z*)u);if(t.p->kind==3){std::copy(t.s.begin(),t.s.end(),s);std::copy(t.v.x.begin(),t.v.x.end(),(Z*)v);}}
struct Tangent {Mat u,v;std::vector<double>s;Tangent(const State&t):u(t.u.l),v(t.v.l),s(t.s.size()){};};
Tangent tangent(const State&t,const Mat&da,const Mat&db){finite(da);Tangent d(t);switch(t.p->kind){case 1:finite(db);d.u=add(mul(da,t.b),mul(t.a,db));break;case 2:d.u=qr_jvp(t.u,t.v,da);break;case 3:{auto x=svd_jvp(t.u,t.s,t.v,da);d.u=x.u;d.v=x.v;d.s=x.s;break;}case 4:d.u=adj(da);break;}finite(d.u);if(t.p->kind==3)finite(d.v);return d;}
void addto(void*p,const Mat&a){auto*x=(Z*)p;for(size_t i=0;i<a.x.size();++i)x[i]+=a.x[i];}
template<class F>int attempt(F f){try{f();error.clear();return 0;}catch(const std::exception&e){error=e.what();return 1;}}
void fatal(int c){if(c){fprintf(stderr,"SAIGA MPI: %s\n",error.c_str());MPI_Abort(MPI_COMM_WORLD,91);std::abort();}}
}
extern "C" const char*saiga_mpi_error(){return error.c_str();}
extern "C" int saiga_mpi_init(){return attempt([]{int initialized=0;MPI_Initialized(&initialized);if(!initialized){int provided;MPI_Init_thread(nullptr,nullptr,MPI_THREAD_FUNNELED,&provided);owns_mpi=true;}});}
extern "C" int saiga_mpi_finalize(){return attempt([]{for(auto x:grids)if(x.second->open)throw std::invalid_argument("open MPI grids");if(owns_mpi){MPI_Finalize();owns_mpi=false;}});}
extern "C" int saiga_mpi_world(){return MPI_Comm_c2f(MPI_COMM_WORLD);}
extern "C" uint64_t saiga_mpi_grid(int cf,int nr,int nc,int b){uint64_t h=0;attempt([&]{auto g=std::make_shared<Grid>(MPI_Comm_f2c(cf),nr,nc,b);h=next_id++;grids[h]=g;});return h;}
extern "C" uint64_t saiga_mpi_plan(uint64_t gh,int kind,int m,int n,int k){uint64_t h=0;attempt([&]{auto g=grids.at(gh);if(!g->open)throw std::invalid_argument("closed grid");int a[4]{kind,m,n,k},lo[4],hi[4];MPI_Allreduce(a,lo,4,MPI_INT,MPI_MIN,g->comm);MPI_Allreduce(a,hi,4,MPI_INT,MPI_MAX,g->comm);require(g->comm,std::equal(lo,lo+4,hi)&&kind>=1&&kind<=4&&m>0&&n>0&&(kind!=1||k>0)&&(kind!=2||m>=n),"invalid/rank-varying operation metadata");auto p=std::make_shared<Plan>(g,kind,m,n,k);h=next_id++;plans[h]=p;});return h;}
extern "C" int saiga_mpi_close_plan(uint64_t h){return attempt([&]{auto p=plans.at(h);if(!p->open)return;require(p->g->comm,p->leases==0,"live reverse tape");--p->g->plans;p->open=false;});}
extern "C" int saiga_mpi_close_grid(uint64_t h){return attempt([&]{grids.at(h)->close();});}
extern "C" int saiga_mpi_validate(uint64_t h,int ok){return attempt([&]{auto p=get(h);require(p->g->comm,ok,"binding shape/activity/alias precondition failed on a rank");});}
extern "C" int saiga_mpi_info(uint64_t h,int*info,int*len){return attempt([&]{auto p=get(h);int a[6]{p->g->rank,p->g->size,p->kind,p->m,p->n,p->k},b[5]{p->a.size(),p->b?p->b->size():1,p->u.size(),p->v?p->r:1,p->v?p->v->size():1};std::copy(a,a+6,info);std::copy(b,b+5,len);});}
extern "C" int saiga_mpi_indices(uint64_t h,int field,int*rows,int*cols){return attempt([&]{auto p=get(h);const Layout*l=field==0?&p->a:field==1?p->b.get():field==2?&p->u:field==4?p->v.get():nullptr;if(!l)throw std::invalid_argument("no matrix field");for(int j=0;j<l->lc;++j)for(int i=0;i<l->lr;++i){rows[i+l->lr*j]=l->row(i);cols[i+l->lr*j]=l->col(j);}});}
extern "C" int saiga_mpi_apply_checked(uint64_t h,const void*a,const void*b,void*u,double*s,void*v){return attempt([&]{auto p=get(h);spans(p,inputs(p,a,b),outputs(p,u,s,v));State t(p,a,b);primal(t);commit(t,u,s,v);});}
extern "C" int saiga_mpi_jvp_checked(uint64_t h,const void*a,const void*da,const void*b,const void*db,void*u,void*du,double*s,double*ds,void*v,void*dv){return attempt([&]{++counts[5];auto p=get(h);shadow_guard(p,a,const_cast<void*>(da),true,b,const_cast<void*>(db),true,u,du,s,ds,v,dv);State t(p,a,b);primal(t);Mat dA(p->a,da),dB(t.b.l);if(p->b)std::copy_n((const Z*)db,dB.x.size(),dB.x.begin());auto d=tangent(t,dA,dB);commit(t,u,s,v);std::copy(d.u.x.begin(),d.u.x.end(),(Z*)du);if(p->v){std::copy(d.s.begin(),d.s.end(),ds);std::copy(d.v.x.begin(),d.v.x.end(),(Z*)dv);}});}
extern "C" uint64_t saiga_mpi_aug_checked(uint64_t h,const void*a,void*ga,int aa,const void*b,void*gb,int ab,void*u,void*gu,double*s,double*gs,void*v,void*gv){uint64_t id=0;attempt([&]{++counts[6];auto p=get(h);shadow_guard(p,a,ga,aa,b,gb,ab,u,gu,s,gs,v,gv);auto t=std::make_shared<State>(p,a,b);primal(*t);if(p->kind==2||p->kind==3)tangent(*t,Mat(p->a),Mat(t->b.l));auto tape=std::make_unique<Tape>(Tape{t,bool(aa),bool(ab),{ga,gb,gu,gs,gv}});commit(*t,u,s,v);id=next_id++;tapes[id]=std::move(tape);++p->leases;});return id;}
extern "C" int saiga_mpi_rev_checked(uint64_t id,void*ga,void*gb,void*gu,double*gs,void*gv){return attempt([&]{++counts[7];auto&t=*tapes.at(id);auto&p=t.state->p;p->check();void*ptr[5]{ga,gb,gu,gs,gv};require(p->g->comm,std::equal(ptr,ptr+5,t.ptr),"reverse shadow storage changed");auto&st=*t.state;Mat gU(p->u,gu),gA(p->a),gB(st.b.l);finite(gU);
 switch(p->kind){case 1:gA=mul(gU,adj(st.b));gB=mul(adj(st.a),gU);break;case 2:gA=qr_vjp(st.u,st.v,gU);break;case 3:{Mat gV(*p->v,gv);finite(gV);std::vector<double>gS(p->r);bool ok=true;for(int i=0;i<p->r;++i)ok&=std::isfinite(gs[i]);require(p->g->comm,ok,"nonfinite SVD seed");MPI_Allreduce(gs,gS.data(),p->r,MPI_DOUBLE,MPI_SUM,p->g->comm);gA=svd_vjp(st.u,st.s,st.v,gU,gS,gV);break;}case 4:gA=adj(gU);break;}
 finite(gA);if(p->b)finite(gB);if(t.aa)addto(ga,gA);if(p->b&&t.ab)addto(gb,gB);std::fill_n((Z*)gu,p->u.size(),Z{});if(p->v){std::fill_n(gs,p->r,0.);std::fill_n((Z*)gv,p->v->size(),Z{});}--p->leases;tapes.erase(id);
 });}
extern "C" void saiga_mpi_apply(uint64_t h,const void*a,const void*b,void*u,double*s,void*v){fatal(saiga_mpi_apply_checked(h,a,b,u,s,v));}
extern "C" void saiga_mpi_apply_fwd(uint64_t h,uint64_t,const void*a,const void*da,const void*b,const void*db,void*u,void*du,double*s,double*ds,void*v,void*dv){auto p=get(h);std::vector<Z>za,zb;if(a==da){za.resize(p->a.size());da=za.data();}if(p->b&&b==db){zb.resize(p->b->size());db=zb.data();}fatal(saiga_mpi_jvp_checked(h,a,da,b,db,u,du,s,ds,v,dv));}
extern "C" void*saiga_mpi_apply_aug(uint64_t h,uint64_t,const void*a,void*da,const void*b,void*db,void*u,void*du,double*s,double*ds,void*v,void*dv){auto t=saiga_mpi_aug_checked(h,a,da,a!=da,b,db,b!=db,u,du,s,ds,v,dv);fatal(t?0:1);return reinterpret_cast<void*>(t);}
extern "C" void saiga_mpi_apply_rev(uint64_t,uint64_t,const void*,void*da,const void*,void*db,void*,void*du,double*,double*ds,void*,void*dv,void*t){fatal(saiga_mpi_rev_checked(reinterpret_cast<uint64_t>(t),da,db,du,ds,dv));}
struct SumTape{std::shared_ptr<Plan>p;bool active;};
extern "C" void saiga_mpi_sum(uint64_t h,const double*x,double*y){auto p=get(h);require(p->g->comm,x&&y&&x!=y&&std::isfinite(*x),"sum buffers/finite input");++counts[4];MPI_Allreduce(x,y,1,MPI_DOUBLE,MPI_SUM,p->g->comm);}
extern "C" void saiga_mpi_sum_fwd(uint64_t h,uint64_t,const double*x,const double*dx,double*y,double*dy){auto p=get(h);spans(p,{{x,8},{dx,8}},{{y,8},{dy,8}});saiga_mpi_sum(h,x,y);double zero=0;MPI_Allreduce(x==dx?&zero:dx,dy,1,MPI_DOUBLE,MPI_SUM,p->g->comm);}
extern "C" void*saiga_mpi_sum_aug(uint64_t h,uint64_t,const double*x,double*dx,double*y,double*dy){auto p=get(h);spans(p,{{x,8}},{{y,8},{dy,8}});if(x!=dx)spans(p,{{x,8},{y,8},{dy,8}},{{dx,8}});uniform(p,x!=dx,false);saiga_mpi_sum(h,x,y);++p->leases;return new SumTape{p,x!=dx};}
extern "C" void saiga_mpi_sum_rev(uint64_t,uint64_t,const double*,double*dx,double*,double*dy,void*t){std::unique_ptr<SumTape>s((SumTape*)t);double x;MPI_Allreduce(dy,&x,1,MPI_DOUBLE,MPI_SUM,s->p->g->comm);if(s->active)*dx+=x;*dy=0;--s->p->leases;}
extern "C" void saiga_mpi_counts(long long*out){std::copy(counts,counts+9,out);}

extern "C" int saiga_mpi_set_fixed_rhs(uint64_t h,const void*b){return attempt([&]{auto p=get(h);require(p->g->comm,p->kind==1&&p->leases==0&&b,"fixed RHS requires product plan without live tape");Mat x(*p->b,b);finite(x);p->fixed_rhs=x.x;});}
namespace {
std::shared_ptr<Plan>fixed_plan(uint64_t h){auto p=get(h);require(p->g->comm,p->kind==1&&!p->fixed_rhs.empty(),"fixed RHS not prepared");return p;}
}
extern "C" void saiga_mpi_fixed_rhs(uint64_t h,const void*a,void*u){auto p=fixed_plan(h);saiga_mpi_apply(h,a,p->fixed_rhs.data(),u,nullptr,nullptr);}
extern "C" void saiga_mpi_fixed_rhs_fwd(uint64_t h,uint64_t,const void*a,const void*da,void*u,void*du){auto p=fixed_plan(h);std::vector<Z>zero(p->b->size());fatal(saiga_mpi_jvp_checked(h,a,da,p->fixed_rhs.data(),zero.data(),u,du,nullptr,nullptr,nullptr,nullptr));}
extern "C" void*saiga_mpi_fixed_rhs_aug(uint64_t h,uint64_t,const void*a,void*ga,void*u,void*gu){auto p=fixed_plan(h);auto id=saiga_mpi_aug_checked(h,a,ga,a!=ga,p->fixed_rhs.data(),p->fixed_rhs.data(),0,u,gu,nullptr,nullptr,nullptr,nullptr);fatal(id?0:1);return reinterpret_cast<void*>(id);}
extern "C" void saiga_mpi_fixed_rhs_rev(uint64_t h,uint64_t,const void*,void*ga,void*,void*gu,void*t){auto p=fixed_plan(h);fatal(saiga_mpi_rev_checked(reinterpret_cast<uint64_t>(t),ga,p->fixed_rhs.data(),gu,nullptr,nullptr));}
