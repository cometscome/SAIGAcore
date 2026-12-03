#include "saiga/enzyme_abi.h"
// Link this module into the differentiated LLVM module, once, explicitly.
#define REGISTER(name) \
void*__enzyme_register_derivative_##name[]={(void*)name,(void*)name##_fwd}; \
void*__enzyme_register_gradient_##name[]={(void*)name,(void*)name##_aug,(void*)name##_rev};
REGISTER(saiga_zmatmul)
REGISTER(saiga_zqr_q)
REGISTER(saiga_zsvd)
