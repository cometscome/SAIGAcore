#include "application.hpp"
#ifndef SAIGA_TEST_PASS
#define SAIGA_TEST_PASS "MPI_CPP_PASS"
#endif
#include "saiga/linalg_c.h"
#include <mpi.h>
#include <vector>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <numeric>
#include <fstream>
#include <string>
void check(int c){if(c)throw std::runtime_error(saiga_mpi_error());}
void near(double x,double y,double tol,const char*s){if(!std::isfinite(x)||!std::isfinite(y)||std::abs(x-y)>tol*std::max({1.,std::abs(x),std::abs(y)}))throw std::runtime_error(std::string(s)+" "+std::to_string(x)+" vs "+std::to_string(y));}
Z value(int i,int j,int which){return Z(std::sin(.31*(i+1)+.7*(j+1)+which),std::cos(.51*(i+1)-.23*(j+1)+which))+(i==j?Z(2*(i+1)):Z{});}
Z direction(int i,int j,int which){return Z(std::sin(.27*(i+1)+.53*(j+1)+which),std::cos(.37*(i+1)-.17*(j+1)+which));}
std::vector<Z>dense(int m,int n,int w){std::vector<Z>x(m*n);for(int j=0;j<n;++j)for(int i=0;i<m;++i)x[i+m*j]=value(i,j,w);return x;}
std::vector<int>indices(uint64_t h,int field,int count,int m,bool cols=false){std::vector<int>i(count),j(count);check(saiga_mpi_indices(h,field,i.data(),j.data()));if(cols)return j;for(int k=0;k<count;++k)i[k]+=m*j[k];return i;}
double reference(int kind,int m,int n,int k,const std::vector<Z>&a,const std::vector<Z>&b){int r=std::min(m,n);std::vector<Z>c(m*n),u(m*r),v(r*n),q(m*n),rr(n*n);std::vector<double>s(r);int status=0;
 if(kind==1)status=saiga_zmatmul_checked(m,n,k,a.data(),b.data(),c.data());
 if(kind==2){status=saiga_zqr_checked(m,n,a.data(),c.data(),rr.data());}
 if(kind==3){status=saiga_zsvd_checked(m,n,a.data(),u.data(),s.data(),v.data());for(int j=0;j<n;++j)for(int i=0;i<m;++i)for(int t=0;t<r-1;++t)c[i+m*j]+=u[i+m*t]*std::sqrt(s[t])*v[t+r*j];}
 if(kind==4)for(int j=0;j<n;++j)for(int i=0;i<m;++i)c[j+n*i]=std::conj(a[i+m*j]);
 if(status)throw std::runtime_error(saiga_linalg_last_error());double y=0;for(size_t i=0;i<c.size();++i)y+=std::real(std::conj(Z(.1+.001*i,-.07+.0003*i))*c[i]);if(kind==3)for(int i=0;i<r;++i)y+=.03*(i+1)*s[i];return y;
}
int main(int argc,char**argv){MPI_Init(&argc,&argv);MPI_Comm comm;int world,np;MPI_Comm_rank(MPI_COMM_WORLD,&world);MPI_Comm_size(MPI_COMM_WORLD,&np);bool reorder=argc>1&&std::string(argv[1])=="reordered";MPI_Comm_split(MPI_COMM_WORLD,0,reorder?np-1-world:world,&comm);int rank;MPI_Comm_rank(comm,&rank);int nr=np==4?2:1;if(argc>2&&std::string(argv[2])=="row")nr=1;uint64_t grid=0;try{
 grid=saiga_mpi_grid(MPI_Comm_c2f(comm),nr,np/nr,1);if(!grid)throw std::runtime_error(saiga_mpi_error());int checks=0;double maxfd=0,maxprimal=0;std::vector<double>observables;
 for(int test=0;test<5;++test){int kind=test<4?test+1:3,m=test==4?4:8,n=test==4?8:4,k=4;if(kind==1)n=6;
  uint64_t h=saiga_mpi_plan(grid,kind,m,n,k);if(!h)throw std::runtime_error(saiga_mpi_error());int info[6],len[5];check(saiga_mpi_info(h,info,len));int am= m,an=kind==1?k:n,bm=k,bn=n,om=kind==4?n:m;
  auto ai=indices(h,0,len[0],am),oi=indices(h,2,len[2],om),ucol=indices(h,2,len[2],om,true);std::vector<int>bi(len[1]);if(kind==1)bi=indices(h,1,len[1],bm);
  auto a0=dense(am,an,0),b0=dense(bm,bn,1);std::vector<Z>a(len[0]),b(len[1]),da(len[0]),db(len[1]);for(int i=0;i<len[0];++i){a[i]=a0[ai[i]];da[i]=direction(ai[i]%am,ai[i]/am,0);}if(kind==1)for(int i=0;i<len[1];++i){b[i]=b0[bi[i]];db[i]=direction(bi[i]%bm,bi[i]/bm,1);}
  auto ac=a,bc=b;uint64_t hp=kind==3?saiga_mpi_plan(grid,1,m,n,std::min(m,n)):h;int pi[6],pl[5];check(saiga_mpi_info(hp,pi,pl));auto ci=kind==3?indices(hp,2,pl[2],m):oi;
  Meta meta{h,hp,kind,len[0],len[1],len[2],len[4],pl[2],std::min(m,n),rank,np,ucol.data(),ci.data()};double y=0,dy=0,seed=-1.3;
  mpi_loss(&meta,a.data(),b.data(),&y);double oracle=reference(kind,m,n,k,a0,b0);near(y,oracle,3e-11,"serial primal");maxprimal=std::max(maxprimal,std::abs(y-oracle));observables.push_back(y);
  mpi_forward(&meta,a.data(),da.data(),b.data(),db.data(),&y,&dy);double jvp=dy;
  Z base(.17,-.09);std::vector<Z>ga(a.size(),base),gb(b.size(),base);dy=rank==np-1?seed:0;
  mpi_reverse(&meta,a.data(),ga.data(),b.data(),gb.data(),&y,&dy,0);near(dy,0,1e-13,"seed consumed");auto gA=ga,gB=gb;double dot=0,total;
  for(size_t i=0;i<a.size();++i){gA[i]-=base;dot+=std::real(std::conj(gA[i])*da[i]);}for(size_t i=0;i<b.size();++i){gB[i]-=base;dot+=std::real(std::conj(gB[i])*db[i]);}MPI_Allreduce(&dot,&total,1,MPI_DOUBLE,MPI_SUM,comm);near(seed*jvp,total,3e-10,"JVP/VJP duality");observables.push_back(jvp);
  for(int field=0;field<(kind==1?2:1);++field){auto&x=field?b:a;auto&ids=field?bi:ai;auto&grad=field?gB:gA;int size=field?bm*bn:am*an;
   for(int coord=0;coord<size;++coord)for(Z phase:{Z(1),Z(0,1)}){auto it=std::find(ids.begin(),ids.end(),coord);int local=it==ids.end()?-1:int(it-ids.begin());double hfd=2e-6,yp,ym,actual=0;
    if(local>=0)x[local]+=hfd*phase;mpi_loss(&meta,a.data(),b.data(),&yp);if(local>=0)x[local]-=2*hfd*phase;mpi_loss(&meta,a.data(),b.data(),&ym);if(local>=0){x[local]=field?bc[local]:ac[local];actual=std::real(std::conj(grad[local])*phase);}MPI_Allreduce(MPI_IN_PLACE,&actual,1,MPI_DOUBLE,MPI_SUM,comm);double fd=seed*(yp-ym)/(2*hfd);near(actual,fd,4e-7,"coordinate finite difference");maxfd=std::max(maxfd,std::abs(fd-actual));++checks;
   }
  }
  dy=rank==np-1?seed:0;mpi_reverse(&meta,a.data(),ga.data(),b.data(),gb.data(),&y,&dy,0);for(size_t i=0;i<a.size();++i)near(std::abs(ga[i]-base-2.*gA[i]),0,2e-11,"baseline a");for(size_t i=0;i<b.size();++i)near(std::abs(gb[i]-base-2.*gB[i]),0,2e-11,"baseline b");
  for(int mode=1;mode<=2;++mode){std::fill(ga.begin(),ga.end(),Z{});std::fill(gb.begin(),gb.end(),Z{});dy=rank==np-1?seed:0;mpi_reverse(&meta,a.data(),ga.data(),b.data(),gb.data(),&y,&dy,mode);if(mode==1)for(size_t i=0;i<a.size();++i)near(std::abs(ga[i]-gA[i]),0,2e-11,"partial a");if(mode==2)for(size_t i=0;i<b.size();++i)near(std::abs(gb[i]-gB[i]),0,2e-11,"partial b");}
  if(a!=ac||b!=bc)throw std::runtime_error("input mutated");std::fill(da.begin(),da.end(),Z{});std::fill(db.begin(),db.end(),Z{});mpi_forward(&meta,a.data(),da.data(),b.data(),db.data(),&y,&dy);near(dy,0,1e-13,"zero tangent");
  if(kind==3)check(saiga_mpi_close_plan(hp));check(saiga_mpi_close_plan(h));if(rank==0)std::cerr<<"case "<<kind<<" "<<m<<"x"<<n<<" passed\n";
 }
 long long counters[9];saiga_mpi_counts(counters);for(int i=0;i<8;++i)if(counters[i]==0)throw std::runtime_error("native/custom operation not exercised");check(saiga_mpi_close_grid(grid));if(rank==0){std::cout<<std::setprecision(17)<<"{\"status\":\"passed\",\"ranks\":"<<np<<",\"reordered\":"<<(reorder?"true":"false")<<",\"grid_rows\":"<<nr<<",\"coordinates\":"<<checks<<",\"max_fd\":"<<maxfd<<",\"max_primal\":"<<maxprimal<<",\"values\":[";for(size_t i=0;i<observables.size();++i)std::cout<<(i?",":"")<<observables[i];std::cout<<"],\"counters\":[";for(int i=0;i<9;++i)std::cout<<(i?",":"")<<counters[i];std::cout<<"]}\n"<<SAIGA_TEST_PASS<<"\n";}
 MPI_Comm_free(&comm);MPI_Finalize();return 0;
 }catch(const std::exception&e){std::cerr<<"rank "<<rank<<": "<<e.what()<<"\n";MPI_Abort(comm,2);return 2;}}
