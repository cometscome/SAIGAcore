#include "saiga_mpi.h"
#define REGISTER(name) \
void*__enzyme_register_derivative_##name[]={(void*)name,(void*)name##_fwd}; \
void*__enzyme_register_gradient_##name[]={(void*)name,(void*)name##_aug,(void*)name##_rev};
REGISTER(saiga_mpi_apply)
REGISTER(saiga_mpi_sum)
REGISTER(saiga_mpi_fixed_rhs)
