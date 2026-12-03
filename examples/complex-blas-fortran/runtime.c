#include <complex.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef double complex Z;
/* Tested Flang-21 ABI: 32-bit BLAS integers, trailing 64-bit character lengths. */
extern void zgemm_(const char *,const char *,const int *,const int *,const int *,
                  const Z *,const Z *,const int *,const Z *,const int *,const Z *,Z *,const int *,size_t,size_t);
typedef struct { int q[8],active[5]; Z alpha,beta; Z *x,*y,*oldc; } Tape;
static void require(int ok,const char *msg) { if(!ok) { fprintf(stderr,"SAIGA complex GEMM: %s\n",msg); abort(); } }
static Z *allocz(size_t n) { Z *p=malloc(n*sizeof(Z));require(p!=NULL,"allocation failed");return p; }
static int overlap(const void *a,size_t na,const void *b,size_t nb) {
    uintptr_t x=(uintptr_t)a,y=(uintptr_t)b;return x<y+nb*sizeof(Z)&&y<x+na*sizeof(Z);
}
static void dimensions(const int *q) {
    require(q[0]=='N'||q[0]=='T'||q[0]=='C',"invalid transpose A");
    require(q[1]=='N'||q[1]=='T'||q[1]=='C',"invalid transpose B");
    for(int i=2;i<8;i++)require(q[i]>0&&q[i]<=1024,"prototype requires extents/strides in 1:1024");
    require(q[5]>=(q[0]=='N'?q[2]:q[4]),"invalid lda");
    require(q[6]>=(q[1]=='N'?q[4]:q[3]),"invalid ldb");
    require(q[7]>=q[2],"invalid ldc");
}
static void sizes(const int *q,size_t *na,size_t *nb,size_t *nc) {
    *na=(size_t)q[5]*(q[0]=='N'?q[4]:q[2]);
    *nb=(size_t)q[6]*(q[1]=='N'?q[3]:q[4]);*nc=(size_t)q[7]*q[3];
}
void saiga_complex_product(const int *q,const Z *alpha,const Z *a,const Z *b,const Z *beta,Z *c) {
    dimensions(q);size_t na,nb,nc;sizes(q,&na,&nb,&nc);
    require(!overlap(c,nc,a,na)&&!overlap(c,nc,b,nb),"destination aliases input");
    require(!overlap(c,nc,alpha,1)&&!overlap(c,nc,beta,1),"destination aliases coefficient");
    char ta=q[0],tb=q[1];
    zgemm_(&ta,&tb,q+2,q+3,q+4,alpha,a,q+5,b,q+6,beta,c,q+7,1,1);
}
static Z getop(const Z *a,int ld,int i,int j,int flag) {
    Z z=flag=='N'?a[i+j*ld]:a[j+i*ld];return flag=='C'?conj(z):z;
}
void *saiga_complex_product_aug(const int *q,int *dq,const Z *alpha,Z *dalpha,const Z *a,Z *da,
                               const Z *b,Z *db,const Z *beta,Z *dbeta,Z *c,Z *dc) {
    (void)dq;dimensions(q);size_t na,nb,nc;sizes(q,&na,&nb,&nc);
    const void *primal[]={alpha,a,b,beta,c};size_t ns[]={1,na,nb,1,nc};
    void *shadow[]={dalpha,da,db,dbeta,dc};
    int active[5];for(int i=0;i<5;i++)active[i]=shadow[i]!=primal[i];
    require(active[4],"active destination workspace required");
    for(int i=0;i<5;i++)if(active[i])for(int j=0;j<5;j++)
      require(!overlap(shadow[i],ns[i],primal[j],ns[j]),"shadow aliases primal");
    for(int i=0;i<5;i++)if(active[i])for(int j=i+1;j<5;j++)if(active[j])
      require(!overlap(shadow[i],ns[i],shadow[j],ns[j]),"overlapping shadows unsupported");
    Tape *t=malloc(sizeof(Tape));require(t!=NULL,"allocation failed");memcpy(t->q,q,8*sizeof(int));memcpy(t->active,active,sizeof(active));
    int m=q[2],n=q[3],k=q[4];t->alpha=*alpha;t->beta=*beta;
    t->x=allocz((size_t)m*k);t->y=allocz((size_t)k*n);t->oldc=allocz((size_t)m*n);
    for(int j=0;j<k;j++)for(int i=0;i<m;i++)t->x[i+j*m]=getop(a,q[5],i,j,q[0]);
    for(int j=0;j<n;j++)for(int i=0;i<k;i++)t->y[i+j*k]=getop(b,q[6],i,j,q[1]);
    for(int j=0;j<n;j++)for(int i=0;i<m;i++)t->oldc[i+j*m]=c[i+j*q[7]];
    saiga_complex_product(q,alpha,a,b,beta,c);return t;
}
void saiga_complex_product_rev(const int *q,int *dq,const Z *alpha,Z *dalpha,const Z *a,Z *da,
                               const Z *b,Z *db,const Z *beta,Z *dbeta,Z *c,Z *dc,void *tape) {
    (void)q;(void)dq;(void)alpha;(void)a;(void)b;(void)beta;(void)c;
    Tape *t=tape;int m=t->q[2],n=t->q[3],k=t->q[4],ldc=t->q[7];
    Z *dx=allocz((size_t)m*k),*dy=allocz((size_t)k*n),*p=allocz((size_t)m*n);
    Z factor=conj(t->alpha),zero=0,one=1;char N='N',C='C';
    zgemm_(&N,&C,&m,&k,&n,&factor,dc,&ldc,t->y,&k,&zero,dx,&m,1,1);
    zgemm_(&C,&N,&k,&n,&m,&factor,t->x,&m,dc,&ldc,&zero,dy,&k,1,1);
    zgemm_(&N,&N,&m,&n,&k,&one,t->x,&m,t->y,&k,&zero,p,&m,1,1);
    for(int j=0;j<k;j++)for(int i=0;i<m;i++){
        Z v=dx[i+j*m];if(t->q[0]=='C')v=conj(v);
        if(t->active[1])da[t->q[0]=='N'?i+j*t->q[5]:j+i*t->q[5]]+=v;
    }
    for(int j=0;j<n;j++)for(int i=0;i<k;i++){
        Z v=dy[i+j*k];if(t->q[1]=='C')v=conj(v);
        if(t->active[2])db[t->q[1]=='N'?i+j*t->q[6]:j+i*t->q[6]]+=v;
    }
    for(int j=0;j<n;j++)for(int i=0;i<m;i++) {
        Z g=dc[i+j*ldc];if(t->active[0])*dalpha+=conj(p[i+j*m])*g;
        if(t->active[3])*dbeta+=conj(t->oldc[i+j*m])*g;
        dc[i+j*ldc]=t->beta==0?0:conj(t->beta)*g;
    }
    free(dx);free(dy);free(p);free(t->x);free(t->y);free(t->oldc);free(t);
}
