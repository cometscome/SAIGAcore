/* Enzyme rules for communication only. No Dirac/Clover/force derivative here.
 * MPI bodies are compiled separately; Enzyme sees this explicit rule boundary.
 * Real and imaginary components obey the same copy/add routing, without conj.
 */
extern void ccs_halo_g(double *,double *);
extern void ccs_halo_s(double *,double *);
extern void ccs_halo_reverse(int,double *,double *,void *);
extern void *ccs_halo_acquire(int);

void *aug_g(double *e,double *de,double *o,double *d_o) {
    void *tape=ccs_halo_acquire(0);
    ccs_halo_g(e,o); return tape;
}
void rev_g(double *e,double *de,double *o,double *d_o,void *tape) {
    ccs_halo_reverse(0,de,d_o,tape);
}
void *aug_s(double *e,double *de,double *o,double *d_o) {
    void *tape=ccs_halo_acquire(1);
    ccs_halo_s(e,o); return tape;
}
void rev_s(double *e,double *de,double *o,double *d_o,void *tape) {
    ccs_halo_reverse(1,de,d_o,tape);
}
void *__enzyme_register_gradient_ccs_g[]={ccs_halo_g,aug_g,rev_g};
void *__enzyme_register_gradient_ccs_s[]={ccs_halo_s,aug_s,rev_s};
