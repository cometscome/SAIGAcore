#define main primitive_test_main
#include "test.cc"
#undef main
#include "rsvd.hpp"
#include <random>
std::vector<Z> times(int m,int n,int k,const std::vector<Z>&a,const std::vector<Z>&b){std::vector<Z>c(m*n);if(saiga_zmatmul_checked(m,n,k,a.data(),b.data(),c.data()))throw std::runtime_error(saiga_linalg_last_error());return c;}
std::vector<Z> conjugate_transpose(int m,int n,const std::vector<Z>&a){std::vector<Z>b(m*n);for(int j=0;j<n;++j)for(int i=0;i<m;++i)b[j+n*i]=std::conj(a[i+m*j]);return b;}
double oracle_rsvd(const std::vector<Z>&l,const std::vector<Z>&r,const std::vector<Z>&o){
 auto a=times(8,8,6,l,r),z=times(8,4,8,a,o);std::vector<Z>q(32),rr(16),uh(16),v(32);std::vector<double>s(4);
 if(saiga_zqr_checked(8,4,z.data(),q.data(),rr.data()))throw std::runtime_error(saiga_linalg_last_error());
 auto b=times(4,8,8,conjugate_transpose(8,4,q),a);
 if(saiga_zsvd_checked(4,8,b.data(),uh.data(),s.data(),v.data()))throw std::runtime_error(saiga_linalg_last_error());
 auto u=times(8,4,4,q,uh);for(int j=0;j<4;++j)for(int i=0;i<8;++i)u[i+8*j]*=j<2?std::sqrt(s[j]):0.;
 auto c=times(8,8,4,u,v);double y=0;for(int i=0;i<64;++i)y+=std::real(std::conj(Z(.1+.001*i,-.07+.0003*i))*c[i]);return y;
}
int main(int argc,char**argv){MPI_Init(&argc,&argv);int np,wr,rank;MPI_Comm_size(MPI_COMM_WORLD,&np);MPI_Comm_rank(MPI_COMM_WORLD,&wr);MPI_Comm comm;bool reorder=argc>1;MPI_Comm_split(MPI_COMM_WORLD,0,reorder?np-1-wr:wr,&comm);MPI_Comm_rank(comm,&rank);
 try{int nr=np==4?2:1;uint64_t grid=saiga_mpi_grid(MPI_Comm_c2f(comm),nr,np/nr,1);if(!grid)check(1);RSVDMeta p{};int cases[11][4]={{1,6,4,8},{1,8,4,6},{2,8,4,0},{4,8,6,0},{4,6,8,0},{1,6,4,8},{1,8,4,6},{4,8,4,0},{3,4,8,0},{1,8,4,4},{1,8,8,4}};
 int lens[11][5],info[6];for(int j=0;j<11;++j){auto x=cases[j];p.h[j]=saiga_mpi_plan(grid,x[0],x[1],x[2],x[3]);if(!p.h[j])check(1);check(saiga_mpi_info(p.h[j],info,lens[j]));}
 auto li=indices(p.h[1],0,lens[1][0],8),ri=indices(p.h[0],0,lens[0][0],6),oi=indices(p.h[0],1,lens[0][1],8),uc=indices(p.h[9],2,lens[9][2],8,true),ci=indices(p.h[10],2,lens[10][2],8);
 p.nu=lens[9][2];p.nc=lens[10][2];p.r=4;p.rank=rank;p.np=np;p.ucol=uc.data();p.cidx=ci.data();
 auto l0=dense(8,6,0),r0=dense(6,8,1);std::mt19937 gen(82314);std::normal_distribution<double>normal;std::vector<Z>o0(32);for(auto&x:o0){double re=normal(gen),im=normal(gen);x=Z(re,im);}
 std::vector<Z>l(li.size()),r(ri.size()),o(oi.size()),dl(li.size()),dr(ri.size());for(size_t i=0;i<l.size();++i){l[i]=l0[li[i]];dl[i]=direction(li[i]%8,li[i]/8,0);}for(size_t i=0;i<r.size();++i){r[i]=r0[ri[i]];dr[i]=direction(ri[i]%6,ri[i]/6,1);}for(size_t i=0;i<o.size();++i)o[i]=o0[oi[i]];
 check(saiga_mpi_set_fixed_rhs(p.h[0],o.data()));
 auto lc=l,rc=r,oc=o;double y=0,dy=0;double oracle=oracle_rsvd(l0,r0,o0);rsvd_loss(&p,l.data(),r.data(),&y);near(y,oracle,1e-10,"RSVD assembled serial reference");double primal=y;
 rsvd_forward(&p,l.data(),dl.data(),r.data(),dr.data(),&y,&dy);double jvp=dy,seed=.7;Z baseline(.13,-.11);std::vector<Z>gl(l.size(),baseline),gr(r.size(),baseline);dy=rank==np-1?seed:0;
 rsvd_reverse(&p,l.data(),gl.data(),r.data(),gr.data(),&y,&dy,0);near(dy,0,1e-13,"RSVD seed");auto gL=gl,gR=gr;double dot=0,total;for(size_t i=0;i<l.size();++i){gL[i]-=baseline;dot+=std::real(std::conj(gL[i])*dl[i]);}for(size_t i=0;i<r.size();++i){gR[i]-=baseline;dot+=std::real(std::conj(gR[i])*dr[i]);}MPI_Allreduce(&dot,&total,1,MPI_DOUBLE,MPI_SUM,comm);near(total,seed*jvp,2e-9,"RSVD duality");
 double maxfd=0;int checks=0;for(int field=0;field<2;++field){auto&x=field?r:l;auto&ids=field?ri:li;auto&g=field?gR:gL;auto&orig=field?rc:lc;for(int coord=0;coord<48;++coord)for(Z phase:{Z(1),Z(0,1)}){auto it=std::find(ids.begin(),ids.end(),coord);int loc=it==ids.end()?-1:int(it-ids.begin());double h=2e-6,yp,ym,actual=0;if(loc>=0)x[loc]+=h*phase;rsvd_loss(&p,l.data(),r.data(),&yp);if(loc>=0)x[loc]-=2*h*phase;rsvd_loss(&p,l.data(),r.data(),&ym);if(loc>=0){x[loc]=orig[loc];actual=std::real(std::conj(g[loc])*phase);}MPI_Allreduce(MPI_IN_PLACE,&actual,1,MPI_DOUBLE,MPI_SUM,comm);double fd=seed*(yp-ym)/(2*h);near(actual,fd,3e-7,"RSVD finite difference");maxfd=std::max(maxfd,std::abs(actual-fd));++checks;}}
 dy=rank==np-1?seed:0;rsvd_reverse(&p,l.data(),gl.data(),r.data(),gr.data(),&y,&dy,0);for(size_t i=0;i<l.size();++i)near(std::abs(gl[i]-baseline-2.*gL[i]),0,2e-10,"RSVD accumulation L");for(size_t i=0;i<r.size();++i)near(std::abs(gr[i]-baseline-2.*gR[i]),0,2e-10,"RSVD accumulation R");
 for(int mode=1;mode<=2;++mode){std::fill(gl.begin(),gl.end(),Z{});std::fill(gr.begin(),gr.end(),Z{});dy=rank==np-1?seed:0;rsvd_reverse(&p,l.data(),gl.data(),r.data(),gr.data(),&y,&dy,mode);auto&g=mode==1?gl:gr;auto&expect=mode==1?gL:gR;for(size_t i=0;i<g.size();++i)near(std::abs(g[i]-expect[i]),0,2e-10,"RSVD partial");}
 if(l!=lc||r!=rc||o!=oc)throw std::runtime_error("RSVD inputs/sample mutated");std::fill(dl.begin(),dl.end(),Z{});std::fill(dr.begin(),dr.end(),Z{});rsvd_forward(&p,l.data(),dl.data(),r.data(),dr.data(),&y,&dy);near(dy,0,1e-12,"RSVD zero tangent");
 for(auto h:p.h)check(saiga_mpi_close_plan(h));check(saiga_mpi_close_grid(grid));if(rank==0)std::cout<<std::setprecision(17)<<"{\"status\":\"passed\",\"ranks\":"<<np<<",\"reordered\":"<<(reorder?"true":"false")<<",\"coordinates\":"<<checks<<",\"max_fd\":"<<maxfd<<",\"values\":["<<primal<<","<<jvp<<"],\"max_primal\":"<<std::abs(primal-oracle)<<"}\nMPI_RSVD_PASS\n";
 MPI_Comm_free(&comm);MPI_Finalize();return 0;
 }catch(const std::exception&e){std::cerr<<rank<<": "<<e.what()<<"\n";MPI_Abort(comm,2);return 2;}
}
