#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <libproc.h>
#include <unistd.h>
#include <gmp.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
extern mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
extern void __gmpn_redc_n(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
extern void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
extern mp_size_t __gmpn_binvert_itch(mp_size_t);
int main(void){
  int sizes[]={16,24,32,48,64,96,128,192,256};
  for(int si=0;si<9;si++){ int n=sizes[si];
    mp_limb_t *a=malloc(8*n), *r=malloc(16*n+64), *m=malloc(8*n), *ip=malloc(8*n), *t=malloc(16*n+64);
    mp_limb_t *sc=malloc(8*(__gmpn_binvert_itch(n)+16));
    for(int i=0;i<n;i++){a[i]=((uint64_t)random()<<33)^random(); m[i]=((uint64_t)random()<<33)^random();} m[0]|=1; m[n-1]|=1ull<<63;
    mp_limb_t inv=1; for(int k=0;k<6;k++) inv*=2-m[0]*inv; inv=-inv;
    __gmpn_binvert(ip,m,n,sc);
    long R= 2000000000L/((long)n*n*20); if(R<200)R=200;
    uint64_t c0=cyc(); for(long i=0;i<R;i++){ mpn_sqr(r,a,n); a[0]^=r[n]; } uint64_t c1=cyc();
    uint64_t c2=cyc(); for(long i=0;i<R;i++){ mpn_mul_n(r,a,m,n); a[0]^=r[n]; } uint64_t c3=cyc();
    uint64_t c4=cyc(); for(long i=0;i<R;i++){ for(int j=0;j<2*n;j++) t[j]=a[j%n]^j; __gmpn_redc_1(a,t,m,n,inv);} uint64_t c5=cyc();
    uint64_t c6=cyc(); for(long i=0;i<R;i++){ for(int j=0;j<2*n;j++) t[j]=a[j%n]^j; __gmpn_redc_n(a,t,m,n,ip);} uint64_t c7=cyc();
    uint64_t c8=cyc(); for(long i=0;i<R;i++){ for(int j=0;j<2*n;j++) t[j]=a[j%n]^j; a[1]^=t[3];} uint64_t c9=cyc();
    double ov=(double)(c9-c8)/R;
    printf("n=%3d limbs (%5d bits): sqr %9.0f  mul_n %9.0f  redc_1 %9.0f  redc_n %9.0f  (copy overhead %.0f subtracted)\n", n, 64*n,
      (double)(c1-c0)/R,(double)(c3-c2)/R,(double)(c5-c4)/R-ov,(double)(c7-c6)/R-ov, ov);
  }
  return 0;
}
