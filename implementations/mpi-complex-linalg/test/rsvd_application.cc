#include "rsvd.hpp"
#include <cmath>
// Matrix-free A(X)=L(RX), A^H(X)=R^H(L^H X). No assembled A.
extern "C" void rsvd_loss(const RSVDMeta*p,const Z*l,const Z*r,double*y){
 Z t[256]{},z[256]{},q[256]{},lh[256]{},rh[256]{},ahq[256]{},b[256]{},uh[256]{},vh[256]{},u[256]{},c[256]{};double s[32]{};
 saiga_mpi_fixed_rhs(p->h[0],r,t);
 saiga_mpi_apply(p->h[1],l,t,z,s,c);
 saiga_mpi_apply(p->h[2],z,r,q,s,c);
 saiga_mpi_apply(p->h[3],l,r,lh,s,c);
 saiga_mpi_apply(p->h[4],r,l,rh,s,c);
 saiga_mpi_apply(p->h[5],lh,q,t,s,c);
 saiga_mpi_apply(p->h[6],rh,t,ahq,s,c);
 saiga_mpi_apply(p->h[7],ahq,r,b,s,c);
 saiga_mpi_apply(p->h[8],b,r,uh,s,vh);
 saiga_mpi_apply(p->h[9],q,uh,u,s,c);
 for(int i=0;i<p->nu;++i){int j=p->ucol[i];u[i]*=j<2?std::sqrt(s[j]):0.;}
 saiga_mpi_apply(p->h[10],u,vh,c,s,t);
 double local=0;
 for(int i=0;i<p->nc;++i){int k=p->cidx[i];local+=std::real(std::conj(Z(.1+.001*k,-.07+.0003*k))*c[i]);}
 saiga_mpi_sum(p->h[0],&local,y);
}
extern "C" void __enzyme_fwddiff(void*,...);
extern "C" void __enzyme_autodiff(void*,...);
extern int enzyme_const,enzyme_dup;
extern "C" void rsvd_forward(const RSVDMeta*p,const Z*l,const Z*dl,const Z*r,const Z*dr,double*y,double*dy){
 __enzyme_fwddiff((void*)rsvd_loss,enzyme_const,p,enzyme_dup,l,dl,enzyme_dup,r,dr,enzyme_dup,y,dy);
}
extern "C" void rsvd_reverse(const RSVDMeta*p,const Z*l,Z*gl,const Z*r,Z*gr,double*y,double*dy,int mode){
 if(mode==1)__enzyme_autodiff((void*)rsvd_loss,enzyme_const,p,enzyme_dup,l,gl,enzyme_const,r,enzyme_dup,y,dy);
 else if(mode==2)__enzyme_autodiff((void*)rsvd_loss,enzyme_const,p,enzyme_const,l,enzyme_dup,r,gr,enzyme_dup,y,dy);
 else __enzyme_autodiff((void*)rsvd_loss,enzyme_const,p,enzyme_dup,l,gl,enzyme_dup,r,gr,enzyme_dup,y,dy);
}
