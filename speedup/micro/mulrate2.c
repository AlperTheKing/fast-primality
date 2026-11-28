#include <stdio.h>
#include <stdint.h>
#include <libproc.h>
#include <unistd.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
#define M16 "mul %0,%0,%16\n mul %1,%1,%16\n mul %2,%2,%16\n mul %3,%3,%16\n mul %4,%4,%16\n mul %5,%5,%16\n mul %6,%6,%16\n mul %7,%7,%16\n mul %8,%8,%16\n mul %9,%9,%16\n mul %10,%10,%16\n mul %11,%11,%16\n mul %12,%12,%16\n mul %13,%13,%16\n mul %14,%14,%16\n mul %15,%15,%16\n"
#define H16 "umulh %0,%0,%16\n umulh %1,%1,%16\n umulh %2,%2,%16\n umulh %3,%3,%16\n umulh %4,%4,%16\n umulh %5,%5,%16\n umulh %6,%6,%16\n umulh %7,%7,%16\n umulh %8,%8,%16\n umulh %9,%9,%16\n umulh %10,%10,%16\n umulh %11,%11,%16\n umulh %12,%12,%16\n umulh %13,%13,%16\n umulh %14,%14,%16\n umulh %15,%15,%16\n"
#define MH16 "mul %0,%0,%16\n umulh %1,%1,%16\n mul %2,%2,%16\n umulh %3,%3,%16\n mul %4,%4,%16\n umulh %5,%5,%16\n mul %6,%6,%16\n umulh %7,%7,%16\n mul %8,%8,%16\n umulh %9,%9,%16\n mul %10,%10,%16\n umulh %11,%11,%16\n mul %12,%12,%16\n umulh %13,%13,%16\n mul %14,%14,%16\n umulh %15,%15,%16\n"
#define OUTS "+r"(a[0]),"+r"(a[1]),"+r"(a[2]),"+r"(a[3]),"+r"(a[4]),"+r"(a[5]),"+r"(a[6]),"+r"(a[7]),"+r"(a[8]),"+r"(a[9]),"+r"(a[10]),"+r"(a[11]),"+r"(a[12]),"+r"(a[13]),"+r"(a[14]),"+r"(a[15])
int main(void){
  const long N=100000000; uint64_t m=0x9E3779B97F4A7C15ull|1;
  { uint64_t a[16]; for(int i=0;i<16;i++)a[i]=2*i+3; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(M16:OUTS:"r"(m));
    printf("mul   16 chains: %.3f cyc/op\n",(double)(cyc()-c0)/(16.0*N)); }
  { uint64_t a[16]; for(int i=0;i<16;i++)a[i]=2*i+3; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(H16:OUTS:"r"(m));
    printf("umulh 16 chains: %.3f cyc/op\n",(double)(cyc()-c0)/(16.0*N)); }
  { uint64_t a[16]; for(int i=0;i<16;i++)a[i]=2*i+3; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(MH16:OUTS:"r"(m));
    printf("mix   16 chains: %.3f cyc/op\n",(double)(cyc()-c0)/(16.0*N)); }
  { uint64_t x=1,b=5; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(
      "adds %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n"
      "adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n adcs %0,%0,%1\n":"+r"(x):"r"(b));
    printf("adcs serial (data+flags) chain: %.3f cyc/op\n",(double)(cyc()-c0)/(16.0*N)); }
  { uint64_t x=1,y=2,z=3,w=4,b=5; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(
      "adds %0,%0,%4\n adcs %1,%1,%4\n adcs %2,%2,%4\n adcs %3,%3,%4\n adcs %0,%0,%4\n adcs %1,%1,%4\n adcs %2,%2,%4\n adcs %3,%3,%4\n"
      "adcs %0,%0,%4\n adcs %1,%1,%4\n adcs %2,%2,%4\n adcs %3,%3,%4\n adcs %0,%0,%4\n adcs %1,%1,%4\n adcs %2,%2,%4\n adcs %3,%3,%4\n":"+r"(x),"+r"(y),"+r"(z),"+r"(w):"r"(b));
    printf("adcs flag-only chain (16 deep): %.3f cyc/op\n",(double)(cyc()-c0)/(16.0*N)); }
  { uint64_t x=1,b=5; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(
      "add %0,%0,%1\n add %0,%0,%1\n add %0,%0,%1\n add %0,%0,%1\n add %0,%0,%1\n add %0,%0,%1\n add %0,%0,%1\n add %0,%0,%1\n":"+r"(x):"r"(b));
    printf("add latency chain: %.3f cyc/op\n",(double)(cyc()-c0)/(8.0*N)); }
  { uint64_t a[16]; for(int i=0;i<16;i++)a[i]=2*i+3; uint64_t c0=cyc();
    for(long i=0;i<N;i++) __asm__ volatile(
     "add %0,%0,%16\n add %1,%1,%16\n add %2,%2,%16\n add %3,%3,%16\n add %4,%4,%16\n add %5,%5,%16\n add %6,%6,%16\n add %7,%7,%16\n add %8,%8,%16\n add %9,%9,%16\n add %10,%10,%16\n add %11,%11,%16\n add %12,%12,%16\n add %13,%13,%16\n add %14,%14,%16\n add %15,%15,%16\n":OUTS:"r"(m));
    printf("add throughput 16 chains: %.3f cyc/op\n",(double)(cyc()-c0)/(16.0*N)); }
  return 0;
}
