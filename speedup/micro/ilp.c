// Prototype: fused multi-stream CIOS Montgomery squaring (same modulus), n limbs, S independent streams.
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <libproc.h>
#include <unistd.h>
#include <gmp.h>
typedef unsigned __int128 u128;
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
// CIOS: t = a*b*R^-1 mod m (result < 2m, non-canonical ok if m < R/4)
#define DEF_CIOS(NAME,S,N) \
static inline __attribute__((always_inline)) void NAME(uint64_t r[S][N], const uint64_t a[S][N], const uint64_t b[S][N], const uint64_t *m, uint64_t minv){ \
  uint64_t t[S][N+2]; memset(t,0,sizeof t); \
  for(int i=0;i<N;i++){ \
    uint64_t c[S]; uint64_t q[S]; \
    for(int s=0;s<S;s++) c[s]=0; \
    for(int j=0;j<N;j++){ for(int s=0;s<S;s++){ u128 p=(u128)a[s][i]*b[s][j]+t[s][j]+c[s]; t[s][j]=(uint64_t)p; c[s]=(uint64_t)(p>>64);} } \
    for(int s=0;s<S;s++){ u128 p=(u128)t[s][N]+c[s]; t[s][N]=(uint64_t)p; t[s][N+1]=(uint64_t)(p>>64); q[s]=t[s][0]*minv; } \
    for(int s=0;s<S;s++){ u128 p=(u128)q[s]*m[0]+t[s][0]; c[s]=(uint64_t)(p>>64);} \
    for(int j=1;j<N;j++){ for(int s=0;s<S;s++){ u128 p=(u128)q[s]*m[j]+t[s][j]+c[s]; t[s][j-1]=(uint64_t)p; c[s]=(uint64_t)(p>>64);} } \
    for(int s=0;s<S;s++){ u128 p=(u128)t[s][N]+c[s]; t[s][N-1]=(uint64_t)p; t[s][N]=t[s][N+1]+(uint64_t)(p>>64);} \
  } \
  for(int s=0;s<S;s++) for(int j=0;j<N;j++) r[s][j]=t[s][j]; \
}
#define BENCH(NAME,S,N) { \
  uint64_t x[S][N]; uint64_t m[N]; for(int j=0;j<N;j++){m[j]=((uint64_t)random()<<33)^random()^j;} m[0]|=1; m[N-1]=(m[N-1]>>3)|(1ull<<60); \
  uint64_t inv=1; for(int k=0;k<6;k++) inv*=2-m[0]*inv; inv=-inv; \
  for(int s=0;s<S;s++) for(int j=0;j<N;j++) x[s][j]=(((uint64_t)random()<<33)^random())>>3; \
  long R=4000000L*16/N/N*16; \
  uint64_t c0=cyc(); for(long it=0;it<R;it++){ NAME(x,x,x,m,inv);} uint64_t c1=cyc(); \
  double per=(double)(c1-c0)/R; printf("n=%2d S=%d: %7.1f cycles per fused call, %7.1f per squaring, %.3f c/limb-product (2n^2 products)\n",N,S,per,per/S,per/S/(2.0*N*N)); \
  volatile uint64_t sink=x[0][0]; (void)sink; }
DEF_CIOS(c16_1,1,16) DEF_CIOS(c16_2,2,16) DEF_CIOS(c16_3,3,16) DEF_CIOS(c16_4,4,16)
DEF_CIOS(c8_1,1,8) DEF_CIOS(c8_2,2,8) DEF_CIOS(c8_3,3,8) DEF_CIOS(c8_4,4,8)
DEF_CIOS(c32_1,1,32) DEF_CIOS(c32_2,2,32) DEF_CIOS(c32_3,3,32)
int main(void){
  BENCH(c8_1,1,8) BENCH(c8_2,2,8) BENCH(c8_3,3,8) BENCH(c8_4,4,8)
  BENCH(c16_1,1,16) BENCH(c16_2,2,16) BENCH(c16_3,3,16) BENCH(c16_4,4,16)
  BENCH(c32_1,1,32) BENCH(c32_2,2,32) BENCH(c32_3,3,32)
  return 0;
}
