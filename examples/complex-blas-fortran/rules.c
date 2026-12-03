/* Default custom-rule ABI duplicates every pointer, including integer metadata.
 * Runtime code is native; Enzyme sees only the boundary and its registration. */
extern void saiga_complex_product(const int *,const void *,const void *,const void *,const void *,void *);
extern void *saiga_complex_product_aug(const int *,int *,const void *,void *,const void *,void *,
                                      const void *,void *,const void *,void *,void *,void *);
extern void saiga_complex_product_rev(const int *,int *,const void *,void *,const void *,void *,
                                      const void *,void *,const void *,void *,void *,void *,void *);
void *__enzyme_register_gradient_saiga_complex_product[]={
    (void *)saiga_complex_product,(void *)saiga_complex_product_aug,(void *)saiga_complex_product_rev};
