/* Measurement-only MPI calls, compiled separately from the numerical library. */
#include <mpi.h>
void ccs_timing_barrier(void) { MPI_Barrier(MPI_COMM_WORLD); }
double ccs_timing_now(void) { return MPI_Wtime(); }
double ccs_timing_max(double local) {
    double global;
    MPI_Allreduce(&local,&global,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    return global;
}
