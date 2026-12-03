/* Bounded blocking MPI binding for CCS: uniform even local extents, periodic
 * time and space, original z-fast rank convention. Gauge full halos and spinor
 * faces are direct owner routes, not staged relays. Prepared Alltoallv buffers
 * are reused. No allocation occurs during a forward/reverse exchange.
 */
#include <mpi.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

typedef struct {
    int open,busy,leases,nrank,rank;
    int nx,ny,nz,nt,px,py,pz,nc,nd;
    size_t length,nrequest,nserve,bytes;
    int *request_count,*request_disp,*serve_count,*serve_disp;
    uint64_t *destination,*source;
    double *request_buffer,*serve_buffer;
    MPI_Comm comm;
} Plan;
static Plan plans[2];
static int initialized,world_rank,world_size;

static void fail(const char *message) {
    fprintf(stderr,"CCS MPI contract failure: %s\n",message);
    int active=0,finalized=0;MPI_Initialized(&active);if(active)MPI_Finalized(&finalized);
    if(active&&!finalized)MPI_Abort(MPI_COMM_WORLD,91);
    abort();
}
static void *allocate(size_t n,size_t size) {
    void *p=calloc(n?n:1,size);if(!p)fail("allocation");return p;
}
static int wrap(int x,int n) { return (x%n+n)%n; }
static size_t index_of(Plan *p,int c,int t,int z,int y,int x,int mu) {
    return c+(size_t)p->nc*(t+(size_t)(p->nt/2+1)*(z+(size_t)(p->nz+2)*(y+(size_t)(p->ny+2)*(x+(size_t)(p->nx+2)*mu))));
}
static double *address(Plan *p,double *e,double *o,uint64_t code) {
    return (code>=p->length?o:e)+(code%p->length);
}
/* Enumerate semantic destination and source coordinates independently of wire
 * transport. Both complex components are adjacent doubles, color first. */
static size_t enumerate(Plan *p,int spin,int *counts,uint64_t *destination,uint64_t *requests,int *cursor) {
    int rx=p->rank/(p->py*p->pz),ry=(p->rank/p->pz)%p->py,rz=p->rank%p->pz;
    size_t total=0;
    for(int parity=0;parity<2;parity++)
    for(int mu=0;mu<p->nd;mu++)
    for(int x=0;x<p->nx+2;x++)for(int y=0;y<p->ny+2;y++)for(int z=0;z<p->nz+2;z++)
    for(int tb=0;tb<=p->nt/2;tb++) {
        int t=2*tb+((x+y+z+parity)&1);
        int outside=(x==0||x==p->nx+1)+(y==0||y==p->ny+1)+(z==0||z==p->nz+1)+(t==0||t==p->nt+1);
        if(!outside || (spin && outside!=1))continue;
        int gx=wrap(rx*p->nx+x-1,p->nx*p->px),gy=wrap(ry*p->ny+y-1,p->ny*p->py);
        int gz=wrap(rz*p->nz+z-1,p->nz*p->pz),tt=wrap(t-1,p->nt)+1;
        int owner=(gx/p->nx*p->py+gy/p->ny)*p->pz+gz/p->nz;
        int sx=gx%p->nx+1,sy=gy%p->ny+1,sz=gz%p->nz+1;
        int sp=(tt+sx+sy+sz)&1;
        /* One route per contiguous component block, not per real scalar. */
        {
            if(counts)counts[owner]++;
            if(destination) {
                int j=cursor[owner]++;
                destination[j]=parity*p->length+index_of(p,0,tb,z,y,x,mu);
                requests[j]=sp*p->length+index_of(p,0,tt/2,sz,sy,sx,mu);
            }
            total++;
        }
    }
    return total;
}
static void prepare_plan(Plan *p,int spin,int nx,int ny,int nz,int nt,int px,int py,int pz) {
    p->nx=nx;p->ny=ny;p->nz=nz;p->nt=nt;p->px=px;p->py=py;p->pz=pz;
    p->rank=world_rank;p->nrank=world_size;p->nc=spin?24:18;p->nd=spin?1:4;
    p->length=(size_t)p->nc*(nt/2+1)*(nz+2)*(ny+2)*(nx+2)*p->nd;
    MPI_Comm_dup(MPI_COMM_WORLD,&p->comm);
    p->request_count=allocate(world_size,sizeof(int));p->request_disp=allocate(world_size,sizeof(int));
    p->serve_count=allocate(world_size,sizeof(int));p->serve_disp=allocate(world_size,sizeof(int));
    p->nrequest=enumerate(p,spin,p->request_count,NULL,NULL,NULL);
    if(p->nrequest>INT_MAX/p->nc)fail("MPI count overflow");
    MPI_Alltoall(p->request_count,1,MPI_INT,p->serve_count,1,MPI_INT,p->comm);
    for(int r=0;r<world_size;r++) {
        if(r) {p->request_disp[r]=p->request_disp[r-1]+p->request_count[r-1];p->serve_disp[r]=p->serve_disp[r-1]+p->serve_count[r-1];}
        p->nserve+=p->serve_count[r];
    }
    if(p->nserve>INT_MAX/p->nc)fail("MPI count overflow");
    p->destination=allocate(p->nrequest,sizeof(uint64_t));p->source=allocate(p->nserve,sizeof(uint64_t));
    uint64_t *requests=allocate(p->nrequest,sizeof(uint64_t));int *cursor=allocate(world_size,sizeof(int));
    memcpy(cursor,p->request_disp,world_size*sizeof(int));
    enumerate(p,spin,NULL,p->destination,requests,cursor);
    MPI_Alltoallv(requests,p->request_count,p->request_disp,MPI_UINT64_T,p->source,p->serve_count,p->serve_disp,MPI_UINT64_T,p->comm);
    free(cursor);free(requests);
    p->request_buffer=allocate(p->nrequest*p->nc,sizeof(double));p->serve_buffer=allocate(p->nserve*p->nc,sizeof(double));
    p->bytes=(p->nrequest+p->nserve)*(sizeof(uint64_t)+p->nc*sizeof(double))+4*world_size*sizeof(int);
    /* Metadata exchange above counts blocks; numerical exchange counts doubles. */
    for(int r=0;r<world_size;r++) {
        p->request_count[r]*=p->nc;p->request_disp[r]*=p->nc;
        p->serve_count[r]*=p->nc;p->serve_disp[r]*=p->nc;
    }
    p->open=1;
}
void ccs_mpi_prepare(int nx,int ny,int nz,int nt,int px,int py,int pz) {
    if(initialized)fail("runtime already prepared");
    int active;MPI_Initialized(&active);if(!active)MPI_Init(NULL,NULL);
    MPI_Comm_rank(MPI_COMM_WORLD,&world_rank);MPI_Comm_size(MPI_COMM_WORLD,&world_size);
    int values[7]={nx,ny,nz,nt,px,py,pz},lo[7],hi[7];
    MPI_Allreduce(values,lo,7,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
    MPI_Allreduce(values,hi,7,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
    for(int i=0;i<7;i++)if(lo[i]!=hi[i]||lo[i]<=0)fail("incompatible geometry");
    if(nx%2||ny%2||nz%2||nt%2||px*py*pz!=world_size)fail("unsupported decomposition");
    prepare_plan(&plans[0],0,nx,ny,nz,nt,px,py,pz);
    prepare_plan(&plans[1],1,nx,ny,nz,nt,px,py,pz);initialized=1;
}
int ccs_halo_ready(int kind) { return kind>=0&&kind<2&&plans[kind].open&&!plans[kind].busy; }
void *ccs_halo_acquire(int kind) {
    if(!ccs_halo_ready(kind))fail("acquire on closed/busy plan");
    plans[kind].leases++;return &plans[kind];
}
static void exchange(int kind,double *e,double *o,int reverse) {
    if(!ccs_halo_ready(kind))fail("exchange on closed/busy plan");
    Plan *p=&plans[kind];p->busy=1;
    if(!reverse) {
        for(size_t j=0;j<p->nserve;j++)memcpy(p->serve_buffer+j*p->nc,address(p,e,o,p->source[j]),p->nc*sizeof(double));
        MPI_Alltoallv(p->serve_buffer,p->serve_count,p->serve_disp,MPI_DOUBLE,p->request_buffer,p->request_count,p->request_disp,MPI_DOUBLE,p->comm);
        for(size_t j=0;j<p->nrequest;j++)memcpy(address(p,e,o,p->destination[j]),p->request_buffer+j*p->nc,p->nc*sizeof(double));
    } else {
        for(size_t j=0;j<p->nrequest;j++) {
            double *dest=address(p,e,o,p->destination[j]);
            memcpy(p->request_buffer+j*p->nc,dest,p->nc*sizeof(double));memset(dest,0,p->nc*sizeof(double));
        }
        MPI_Alltoallv(p->request_buffer,p->request_count,p->request_disp,MPI_DOUBLE,p->serve_buffer,p->serve_count,p->serve_disp,MPI_DOUBLE,p->comm);
        for(size_t j=0;j<p->nserve;j++) {
            double *src=address(p,e,o,p->source[j]);
            for(int c=0;c<p->nc;c++)src[c]+=p->serve_buffer[j*p->nc+c];
        }
    }
    p->busy=0;
}
void ccs_halo_g(double *e,double *o) {exchange(0,e,o,0);}
void ccs_halo_s(double *e,double *o) {exchange(1,e,o,0);}
void ccs_halo_reverse(int kind,double *e,double *o,void *tape) {
    if(kind<0||kind>1||tape!=&plans[kind]||plans[kind].leases<=0)fail("invalid reverse lease");
    exchange(kind,e,o,1);plans[kind].leases--;
}
/* Raw transpose export is for independent adjoint-map tests, not AD dispatch. */
void ccs_halo_transpose(int kind,double *e,double *o) {exchange(kind,e,o,1);}
int ccs_mpi_close(void) {
    if(!initialized)return 0;
    int bad=plans[0].leases||plans[1].leases||plans[0].busy||plans[1].busy,any;
    MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);if(any)return 1;
    for(int i=0;i<2;i++) {
        Plan *p=&plans[i];free(p->request_count);free(p->request_disp);free(p->serve_count);free(p->serve_disp);
        free(p->destination);free(p->source);free(p->request_buffer);free(p->serve_buffer);
        MPI_Comm_free(&p->comm);memset(p,0,sizeof(*p));
    }
    initialized=0;return 0;
}
void ccs_mpi_finish(void) {if(ccs_mpi_close())fail("pending reverse at finalization");MPI_Finalize();}
void ccs_mpi_info(int *info) {
    Plan *p=&plans[0];int a[9]={p->nx,p->ny,p->nz,p->nt,p->px,p->py,p->pz,world_rank,world_size};memcpy(info,a,sizeof(a));
}
void ccs_mpi_sum(double *value,int count) {MPI_Allreduce(MPI_IN_PLACE,value,count,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);}
void ccs_mpi_gather(double *local,double *all,int count) {MPI_Allgather(local,count,MPI_DOUBLE,all,count,MPI_DOUBLE,MPI_COMM_WORLD);}
void ccs_mpi_memory(uint64_t *bytes) {bytes[0]=plans[0].bytes;bytes[1]=plans[1].bytes;}
int ccs_mpi_activity(int mode) {
    int lo,hi;MPI_Allreduce(&mode,&lo,1,MPI_INT,MPI_MIN,MPI_COMM_WORLD);
    MPI_Allreduce(&mode,&hi,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);return lo==hi?0:1;
}
void ccs_mpi_abort(void) {MPI_Abort(MPI_COMM_WORLD,92);}
