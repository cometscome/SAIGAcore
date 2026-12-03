#pragma once
#include "saiga_mpi.h"
#include <complex>
using Z=std::complex<double>;
struct Meta {uint64_t h,hp;int kind,na,nb,nu,nv,nc,r,rank,np;const int*ucol;const int*cidx;};
extern "C" void mpi_loss(const Meta*,const Z*,const Z*,double*);
extern "C" void mpi_forward(const Meta*,const Z*,const Z*,const Z*,const Z*,double*,double*);
extern "C" void mpi_reverse(const Meta*,const Z*,Z*,const Z*,Z*,double*,double*,int);
