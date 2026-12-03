#pragma once
#include <mpi.h>
#include <complex>
#include <vector>
#include <memory>
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <climits>
namespace sm {
using Z=std::complex<double>;
extern long long counts[9];
void require(MPI_Comm,bool,const char*);
struct Grid {
 MPI_Comm comm=MPI_COMM_NULL; int rank,size,nr,nc,pr,pc,block,ctx,sys,plans=0; bool open=true;
 Grid(MPI_Comm,int,int,int); void close();
};
struct Layout {
 std::shared_ptr<Grid> g; int m,n,lr,lc,d[9];
 Layout(std::shared_ptr<Grid>,int,int);
 int size()const{return lr*lc;}
 int row(int i)const; int col(int j)const;
 int index(int i,int j)const; // -1 if this process does not own (i,j)
};
struct Mat {
 Layout l;std::vector<Z>x;
 explicit Mat(Layout l):l(l),x(l.size()){}
 Mat(Layout l,const void*p):Mat(l){std::copy_n(static_cast<const Z*>(p),x.size(),x.begin());}
};
void finite(const Mat&);
Mat adj(const Mat&);
Mat mul(const Mat&,const Mat&);
Mat add(Mat,const Mat&,double scale=1);
Mat right_solve(Mat,const Mat&,bool adjoint);
std::vector<Z> small(const Mat&); // only r*r core matrices, never a full m*n input
Mat from_small(Layout,const std::vector<Z>&);
void qr(const Mat&,Mat&,Mat&);
void svd(const Mat&,Mat&,std::vector<double>&,Mat&);
Mat qr_jvp(const Mat&,const Mat&,const Mat&);
Mat qr_vjp(const Mat&,const Mat&,const Mat&);
struct SvdD {Mat u;std::vector<double>s;Mat v;};
SvdD svd_jvp(const Mat&,const std::vector<double>&,const Mat&,const Mat&);
Mat svd_vjp(const Mat&,const std::vector<double>&,const Mat&,const Mat&,const std::vector<double>&,const Mat&);
}
