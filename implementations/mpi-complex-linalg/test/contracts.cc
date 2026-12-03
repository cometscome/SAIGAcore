#define main primitive_test_main
#include "test.cc"
#undef main
void expect(bool ok,const char*s){if(!ok)throw std::runtime_error(s);}
struct Buffers {int lens[5];std::vector<Z>a,b,u,v,ga,gb,gu,gv;std::vector<double>s,gs;
 Buffers(uint64_t h){int info[6];check(saiga_mpi_info(h,info,lens));a.resize(lens[0]);b.resize(lens[1]);u.resize(lens[2]);s.resize(lens[3]);v.resize(lens[4]);ga=a;gb=b;gu=u;gs=s;gv=v;}
 uint64_t aug(uint64_t h){return saiga_mpi_aug_checked(h,a.data(),ga.data(),1,b.data(),gb.data(),1,u.data(),gu.data(),s.data(),gs.data(),v.data(),gv.data());}
 int rev(uint64_t t){return saiga_mpi_rev_checked(t,ga.data(),gb.data(),gu.data(),gs.data(),gv.data());}
};
int main(int argc,char**argv){MPI_Init(&argc,&argv);int rank,np;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&np);try{
 uint64_t bad=saiga_mpi_grid(MPI_Comm_c2f(MPI_COMM_WORLD),1,np,0);expect(!bad,"invalid grid accepted");
 int nr=np==4?2:1,nc=np/nr,block=2;uint64_t g=saiga_mpi_grid(MPI_Comm_c2f(MPI_COMM_WORLD),nr,nc,block);expect(g,"grid");
 expect(!saiga_mpi_plan(g,1,rank==np-1?0:8,8,8),"rank-local metadata error accepted");
 uint64_t h=saiga_mpi_plan(g,4,8,8,0);Buffers x(h);auto ids=indices(h,0,x.lens[0],8),out=indices(h,2,x.lens[2],8);
 // Independent block-cyclic owner/local order, not the runtime's inverse map.
 std::vector<int>expected;for(int j=0;j<8;++j)if((j/block)%nc==rank%nc)for(int i=0;i<8;++i)if((i/block)%nr==rank/nc)expected.push_back(i+8*j);
 expect(ids==expected&&out==expected,"physical ownership/order map");
 for(size_t i=0;i<x.a.size();++i)x.a[i]=Z(ids[i]+.5,-2*ids[i]-1.25);
 check(saiga_mpi_apply_checked(h,x.a.data(),x.b.data(),x.u.data(),x.s.data(),x.v.data()));
 for(size_t i=0;i<x.u.size();++i){int row=out[i]%8,col=out[i]/8,k=col+8*row;near(std::abs(x.u[i]-std::conj(Z(k+.5,-2*k-1.25))),0,1e-13,"physical adjoint labels");}
 auto original=x.a;std::fill(x.gu.begin(),x.gu.end(),Z(.3,.2));std::fill(x.ga.begin(),x.ga.end(),Z(.1,-.1));
 auto t=x.aug(h);expect(t,"augmented");expect(saiga_mpi_close_plan(h)!=0,"closed live tape");expect(saiga_mpi_close_grid(g)!=0,"closed live grid");
 // Saved primitive state must survive mutation between forward and reverse.
 std::fill(x.a.begin(),x.a.end(),Z(99,88));check(x.rev(t));for(auto z:x.ga)near(std::abs(z-Z(.4,-.3)),0,1e-13,"reverse additive baseline");for(auto z:x.gu)expect(z==Z{},"output seed not consumed");expect(x.rev(t)!=0,"tape reused");
 x.a=original;auto prev=x.a;expect(saiga_mpi_apply_checked(h,x.a.data(),x.b.data(),rank==np-1?x.a.data():x.u.data(),x.s.data(),x.v.data())!=0,"rank-local alias accepted");expect(x.a==prev,"alias failure mutated input");
 if(np>1)expect(!saiga_mpi_aug_checked(h,x.a.data(),x.ga.data(),rank!=np-1,x.b.data(),x.gb.data(),0,x.u.data(),x.gu.data(),x.s.data(),x.gs.data(),x.v.data(),x.gv.data()),"rank-varying activity accepted");
 check(saiga_mpi_close_plan(h));
 for(int kind:{2,3}){auto op=saiga_mpi_plan(g,kind,8,8,0);Buffers b(op);auto ii=indices(op,0,b.lens[0],8);for(size_t i=0;i<ii.size();++i)b.a[i]=kind==3&&ii[i]%8==ii[i]/8?1.:0.;std::fill(b.u.begin(),b.u.end(),Z(42,17));auto old=b.u;expect(b.aug(op)==0,"singular/degenerate domain accepted");expect(b.u==old,"domain failure committed output");check(saiga_mpi_close_plan(op));}
 // A phase-dependent singular-vector seed must fail without gradient commit;
 // the owned tape remains usable after correcting the seed.
 auto hs=saiga_mpi_plan(g,3,8,8,0);Buffers sv(hs);auto si=indices(hs,0,sv.lens[0],8);auto source=dense(8,8,0);for(size_t i=0;i<si.size();++i)sv.a[i]=source[si[i]];
 auto ts=sv.aug(hs);expect(ts,"SVD aug");for(size_t i=0;i<sv.gu.size();++i)sv.gu[i]=Z(0,1)*sv.u[i];auto seeds=sv.gu,baseline=sv.ga;expect(sv.rev(ts)!=0,"phase-dependent SVD seed accepted");expect(sv.gu==seeds&&sv.ga==baseline,"failed reverse committed seeds/gradients");std::fill(sv.gu.begin(),sv.gu.end(),Z{});check(sv.rev(ts));check(saiga_mpi_close_plan(hs));
 auto hp=saiga_mpi_plan(g,1,8,8,8);Buffers b(hp);auto ai=indices(hp,0,b.lens[0],8),bi=indices(hp,1,b.lens[1],8);auto a0=dense(8,8,0),b0=dense(8,8,1);for(size_t i=0;i<ai.size();++i)b.a[i]=a0[ai[i]];for(size_t i=0;i<bi.size();++i)b.b[i]=b0[bi[i]];
 check(saiga_mpi_set_fixed_rhs(hp,b.b.data()));std::fill(b.gu.begin(),b.gu.end(),Z(1));auto tape=b.aug(hp);expect(tape,"product aug");expect(saiga_mpi_set_fixed_rhs(hp,b.b.data())!=0,"fixed RHS changed under live tape");std::fill(b.a.begin(),b.a.end(),Z(99));std::fill(b.b.begin(),b.b.end(),Z(88));check(b.rev(tape));
 for(size_t k=0;k<ai.size();++k){int j=ai[k]/8;Z want=0;for(int n=0;n<8;++n)want+=std::conj(b0[j+8*n]);near(std::abs(b.ga[k]-want),0,1e-11,"saved B reverse");}
 for(size_t k=0;k<bi.size();++k){int i=bi[k]%8;Z want=0;for(int m=0;m<8;++m)want+=std::conj(a0[m+8*i]);near(std::abs(b.gb[k]-want),0,1e-11,"saved A reverse");}
 double local=rank+.5,output=0,base=.4,seed=.3*(rank+1);auto st=saiga_mpi_sum_aug(hp,hp,&local,&base,&output,&seed);expect(saiga_mpi_close_plan(hp)!=0,"closed sum tape");saiga_mpi_sum_rev(hp,hp,&local,&base,&output,&seed,st);near(base,.4+.3*np*(np+1)/2,1e-13,"sum pullback rank uses");expect(seed==0,"sum seed consume");
 check(saiga_mpi_close_plan(hp));check(saiga_mpi_close_grid(g));check(saiga_mpi_close_grid(g));if(rank==0)std::cout<<"MPI_CONTRACTS_PASS ranks "<<np<<" block 2\n";MPI_Finalize();return 0;
 }catch(const std::exception&e){std::cerr<<rank<<": "<<e.what()<<"\n";MPI_Abort(MPI_COMM_WORLD,2);return 2;}}
