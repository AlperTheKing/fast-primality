// Microbenchmark: scalar 64x64 multiply throughput/latency and GMP mpn costs on this core.
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <libproc.h>
#include <unistd.h>
#include <gmp.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
static uint64_t ins(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_instructions; }
extern mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
extern void __gmpn_sqr_basecase(mp_ptr, mp_srcptr, mp_size_t);
extern void __gmpn_mul_basecase(mp_ptr, mp_srcptr, mp_size_t, mp_srcptr, mp_size_t);
int main(void){
  const long N = 200000000;
  // 1. MUL throughput: 8 independent chains
  { uint64_t a[8]={3,5,7,9,11,13,15,17}; uint64_t m=0x9E3779B97F4A7C15ull;
    uint64_t c0=cyc();
    for(long i=0;i<N;i++){
      __asm__ volatile("mul %0,%0,%8\n mul %1,%1,%8\n mul %2,%2,%8\n mul %3,%3,%8\n mul %4,%4,%8\n mul %5,%5,%8\n mul %6,%6,%8\n mul %7,%7,%8\n"
        :"+r"(a[0]),"+r"(a[1]),"+r"(a[2]),"+r"(a[3]),"+r"(a[4]),"+r"(a[5]),"+r"(a[6]),"+r"(a[7]):"r"(m));
    }
    uint64_t c1=cyc(); printf("mul   throughput: %.3f cycles per mul (8 chains)\n",(double)(c1-c0)/(8.0*N)); }
  { uint64_t a[8]={3,5,7,9,11,13,15,17}; uint64_t m=0x9E3779B97F4A7C15ull;
    uint64_t c0=cyc();
    for(long i=0;i<N;i++){
      __asm__ volatile("umulh %0,%0,%8\n umulh %1,%1,%8\n umulh %2,%2,%8\n umulh %3,%3,%8\n umulh %4,%4,%8\n umulh %5,%5,%8\n umulh %6,%6,%8\n umulh %7,%7,%8\n"
        :"+r"(a[0]),"+r"(a[1]),"+r"(a[2]),"+r"(a[3]),"+r"(a[4]),"+r"(a[5]),"+r"(a[6]),"+r"(a[7]):"r"(m|1));
    }
    uint64_t c1=cyc(); printf("umulh throughput: %.3f cycles per umulh (8 chains)\n",(double)(c1-c0)/(8.0*N)); }
  { uint64_t a[8]={3,5,7,9,11,13,15,17}; uint64_t m=0x9E3779B97F4A7C15ull;
    uint64_t c0=cyc();
    for(long i=0;i<N;i++){
      __asm__ volatile("mul %0,%0,%8\n umulh %1,%1,%8\n mul %2,%2,%8\n umulh %3,%3,%8\n mul %4,%4,%8\n umulh %5,%5,%8\n mul %6,%6,%8\n umulh %7,%7,%8\n"
        :"+r"(a[0]),"+r"(a[1]),"+r"(a[2]),"+r"(a[3]),"+r"(a[4]),"+r"(a[5]),"+r"(a[6]),"+r"(a[7]):"r"(m|1));
    }
    uint64_t c1=cyc(); printf("mixed mul/umulh : %.3f cycles per op (8 chains)\n",(double)(c1-c0)/(8.0*N)); }
  { uint64_t a=3; uint64_t m=0x9E3779B97F4A7C15ull; uint64_t c0=cyc();
    for(long i=0;i<N;i++){ __asm__ volatile("mul %0,%0,%1\n mul %0,%0,%1\n mul %0,%0,%1\n mul %0,%0,%1\n":"+r"(a):"r"(m)); }
    uint64_t c1=cyc(); printf("mul   latency   : %.3f cycles\n",(double)(c1-c0)/(4.0*N)); }
  { uint64_t a=3; uint64_t m=0x9E3779B97F4A7C15ull; uint64_t c0=cyc();
    for(long i=0;i<N;i++){ __asm__ volatile("umulh %0,%0,%1\n umulh %0,%0,%1\n umulh %0,%0,%1\n umulh %0,%0,%1\n":"+r"(a):"r"(m)); }
    uint64_t c1=cyc(); printf("umulh latency   : %.3f cycles\n",(double)(c1-c0)/(4.0*N)); }
  // adds/adcs throughput, 1 carry chain vs 4 independent chains (flags renamed?)
  { uint64_t a0=1,a1=2,a2=3,a3=4,b=5; uint64_t c0=cyc();
    for(long i=0;i<N;i++){ __asm__ volatile("adds %0,%0,%4\n adcs %1,%1,%4\n adcs %2,%2,%4\n adcs %3,%3,%4\n adcs %0,%0,%4\n adcs %1,%1,%4\n adcs %2,%2,%4\n adc %3,%3,%4\n":"+r"(a0),"+r"(a1),"+r"(a2),"+r"(a3):"r"(b)); }
    uint64_t c1=cyc(); printf("adcs chain      : %.3f cycles per adcs (1 serial carry chain)\n",(double)(c1-c0)/(8.0*N)); }
  // GMP mpn costs
  for (int n=8;n<=64;n*=2){
    mp_limb_t *a=malloc(8*n), *r=malloc(16*n), *m=malloc(8*n);
    for(int i=0;i<n;i++){a[i]=random()*0x100000001ull+i; m[i]=random()*0x100000001ull+7*i;} m[0]|=1; m[n-1]|=1ull<<63;
    mp_limb_t inv=1; for(int k=0;k<6;k++) inv*=2-m[0]*inv; inv=-inv;
    long R = 20000000L/(n*n/16+1);
    uint64_t c0=cyc(); for(long i=0;i<R;i++){ mpn_sqr(r,a,n); a[0]^=r[n]; } uint64_t c1=cyc();
    uint64_t c2=cyc(); for(long i=0;i<R;i++){ mpn_mul_n(r,a,m,n); a[0]^=r[n]; } uint64_t c3=cyc();
    uint64_t c4=cyc(); for(long i=0;i<R;i++){ mpn_sqr(r,a,n); __gmpn_redc_1(a,r,m,n,inv); } uint64_t c5=cyc();
    uint64_t c6=cyc(); for(long i=0;i<R;i++){ for(int j=0;j<2*n;j++) r[j]=a[j%n]^j; __gmpn_redc_1(a,r,m,n,inv);} uint64_t c7=cyc();
    double sq=(double)(c1-c0)/R, mu=(double)(c3-c2)/R, sr=(double)(c5-c4)/R, rd=(double)(c7-c6)/R;
    printf("n=%2d limbs: sqr %8.0f cyc (%.3f c/limb^2 of n^2/2), mul_n %8.0f (%.3f c per n^2), sqr+redc_1 %8.0f, redc_1~ %8.0f (%.3f c/n^2)\n",
      n, sq, sq/(n*n/2.0), mu, mu/(n*(double)n), sr, rd, rd/(n*(double)n));
    free(a);free(r);free(m);
  }
  return 0;
}
