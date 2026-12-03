#include "application.hpp"
#include <cmath>
extern "C" void mpi_loss(const Meta*p,const Z*a,const Z*b,double*y){
 Z u[256]{},v[256]{},c[256]{};double s[32]{};
 saiga_mpi_apply(p->h,a,b,u,s,v);
 double local=0;
 if(p->kind==3){
  for(int i=0;i<p->nu;++i){int j=p->ucol[i];u[i]*=j<p->r-1?std::sqrt(s[j]):0.;}
  saiga_mpi_apply(p->hp,u,v,c,s,v); // product ignores last two workspaces
  for(int i=0;i<p->nc;++i){int k=p->cidx[i];local+=std::real(std::conj(Z(.1+.001*k,-.07+.0003*k))*c[i]);}
  // Replicated singular-value uses on every rank, with distinct weights.
  for(int i=0;i<p->r;++i)local+=.03*(p->rank+1)/(p->np*(p->np+1)/2.)*(i+1)*s[i];
 }else{
  for(int i=0;i<p->nu;++i){int k=p->cidx[i];local+=std::real(std::conj(Z(.1+.001*k,-.07+.0003*k))*u[i]);}
 }
 double global=0;saiga_mpi_sum(p->h,&local,&global);
 double weighted=global*(p->rank+1)/(p->np*(p->np+1)/2.);
 saiga_mpi_sum(p->h,&weighted,y);
}
extern "C" void __enzyme_fwddiff(void*,...);
extern "C" void __enzyme_autodiff(void*,...);
extern int enzyme_const,enzyme_dup;
extern "C" void mpi_forward(const Meta*p,const Z*a,const Z*da,const Z*b,const Z*db,double*y,double*dy){
 __enzyme_fwddiff((void*)mpi_loss,enzyme_const,p,enzyme_dup,a,da,enzyme_dup,b,db,enzyme_dup,y,dy);
}
extern "C" void mpi_reverse(const Meta*p,const Z*a,Z*ga,const Z*b,Z*gb,double*y,double*dy,int mode){
 if(mode==1)__enzyme_autodiff((void*)mpi_loss,enzyme_const,p,enzyme_dup,a,ga,enzyme_const,b,enzyme_dup,y,dy);
 else if(mode==2)__enzyme_autodiff((void*)mpi_loss,enzyme_const,p,enzyme_const,a,enzyme_dup,b,gb,enzyme_dup,y,dy);
 else __enzyme_autodiff((void*)mpi_loss,enzyme_const,p,enzyme_dup,a,ga,enzyme_dup,b,gb,enzyme_dup,y,dy);
}
