#pragma once
#include "application.hpp"
struct RSVDMeta {uint64_t h[11];int nu,nc,r,rank,np;const int*ucol;const int*cidx;};
extern "C" void rsvd_loss(const RSVDMeta*,const Z*,const Z*,double*);
extern "C" void rsvd_forward(const RSVDMeta*,const Z*,const Z*,const Z*,const Z*,double*,double*);
extern "C" void rsvd_reverse(const RSVDMeta*,const Z*,Z*,const Z*,Z*,double*,double*,int);
