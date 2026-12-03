/* Explicit-shape, same-compiler Fortran storage; C exports use interoperable kinds. */
#define UOWN (COL,COL,NT,NZ,NY,NX,NDIM)
#define SOWN (COL,SPIN,NT,NZ,NY,NX)
#define UHALO (COL,COL,0:NTH,0:NZ1,0:NY1,0:NX1,NDIM)
#define SHALO (COL,SPIN,0:NTH,0:NZ1,0:NY1,0:NX1)
#define CPACK (CLSPH,0:NTH,NZ,NY,NX,2)
