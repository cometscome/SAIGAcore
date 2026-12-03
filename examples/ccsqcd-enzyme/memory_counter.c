/* Optional serial-only linker instrumentation. Accounts for allocations made
 * by linked application/AD objects; not Python or external Fortran runtime.
 * glibc usable bytes include allocator rounding, but exclude allocator metadata.
 */
#include <stddef.h>
#include <stdint.h>
#include <malloc.h>

void *__real_malloc(size_t);
void *__real_calloc(size_t,size_t);
void *__real_realloc(void *,size_t);
void __real_free(void *);
static int64_t live, baseline, peak, requested, usable, allocations, frees, reallocations;

static void added(void *p,size_t request) {
    if (!p) return;
    int64_t bytes=(int64_t)malloc_usable_size(p);
    live+=bytes; requested+=(int64_t)request; usable+=bytes; allocations++;
    if (live>peak) peak=live;
}
void *__wrap_malloc(size_t n) { void *p=__real_malloc(n); added(p,n); return p; }
void *__wrap_calloc(size_t n,size_t s) { void *p=__real_calloc(n,s); added(p,n*s); return p; }
void __wrap_free(void *p) {
    if (p) { live-=(int64_t)malloc_usable_size(p); frees++; }
    __real_free(p);
}
void *__wrap_realloc(void *p,size_t n) {
    int64_t old=p?(int64_t)malloc_usable_size(p):0;
    void *q=__real_realloc(p,n);
    if (q || n==0) live-=old;
    reallocations++;
    added(q,n);
    return q;
}
void ccs_memory_reset(void) {
    baseline=live; peak=live; requested=usable=allocations=frees=reallocations=0;
}
void ccs_memory_stats(int64_t *out) {
    out[0]=live-baseline; out[1]=peak-baseline; out[2]=requested;
    out[3]=usable; out[4]=allocations; out[5]=frees; out[6]=reallocations;
}
