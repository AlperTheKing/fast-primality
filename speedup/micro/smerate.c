// SME microbenchmarks on Apple M4: UMOPA (u16 -> u64, 4-way) throughput/latency, MOVA, streaming SVE ops, smstart cost.
#include <stdio.h>
#include <stdint.h>
#include <libproc.h>
#include <unistd.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
#define REP8(x) x x x x x x x x
int main(void){
  const long N=20000000;
  uint64_t c0,c1;
  // smstart/smstop round trip
  c0=cyc(); for(long i=0;i<N/10;i++){ __asm__ volatile("smstart\n smstop\n":::"memory","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31"); } c1=cyc();
  printf("smstart+smstop: %.1f cycles\n",(double)(c1-c0)/(N/10));
  c0=cyc(); for(long i=0;i<N/10;i++){ __asm__ volatile("smstart sm\n smstop sm\n":::"memory","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31"); } c1=cyc();
  printf("smstart sm+smstop sm: %.1f cycles\n",(double)(c1-c0)/(N/10));
  // UMOPA throughput, 8 tiles independent
  __asm__ volatile("smstart\n ptrue p0.h\n ptrue p1.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n smstop\n":::"memory","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
     "mov x9, %0\n"
     "1:\n"
     REP8("umopa za0.d, p0/m, p0/m, z0.h, z1.h\n umopa za1.d, p0/m, p0/m, z0.h, z1.h\n umopa za2.d, p0/m, p0/m, z0.h, z1.h\n umopa za3.d, p0/m, p0/m, z0.h, z1.h\n umopa za4.d, p0/m, p0/m, z0.h, z1.h\n umopa za5.d, p0/m, p0/m, z0.h, z1.h\n umopa za6.d, p0/m, p0/m, z0.h, z1.h\n umopa za7.d, p0/m, p0/m, z0.h, z1.h\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("UMOPA za.d u16 (8 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // UMOPA latency: same tile
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
     "mov x9, %0\n"
     "1:\n" REP8("umopa za0.d, p0/m, p0/m, z0.h, z1.h\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("UMOPA za.d u16 (1 tile, dependent): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*8.0));
  // 2 tiles alternating
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
     "mov x9, %0\n"
     "1:\n" REP8("umopa za0.d, p0/m, p0/m, z0.h, z1.h\n umopa za1.d, p0/m, p0/m, z0.h, z1.h\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("UMOPA za.d u16 (2 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*16.0));
  // 4 tiles
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
     "mov x9, %0\n"
     "1:\n" REP8("umopa za0.d, p0/m, p0/m, z0.h, z1.h\n umopa za1.d, p0/m, p0/m, z0.h, z1.h\n umopa za2.d, p0/m, p0/m, z0.h, z1.h\n umopa za3.d, p0/m, p0/m, z0.h, z1.h\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("UMOPA za.d u16 (4 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*32.0));
  // FMOPA f64 throughput 8 tiles
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n zero {za}\n fdup z0.d, #1.0\n fdup z1.d, #0.5\n"
     "mov x9, %0\n"
     "1:\n" REP8("fmopa za0.d, p0/m, p0/m, z0.d, z1.d\n fmopa za1.d, p0/m, p0/m, z0.d, z1.d\n fmopa za2.d, p0/m, p0/m, z0.d, z1.d\n fmopa za3.d, p0/m, p0/m, z0.d, z1.d\n fmopa za4.d, p0/m, p0/m, z0.d, z1.d\n fmopa za5.d, p0/m, p0/m, z0.d, z1.d\n fmopa za6.d, p0/m, p0/m, z0.d, z1.d\n fmopa za7.d, p0/m, p0/m, z0.d, z1.d\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("FMOPA za.d f64 (8 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // FMOPA f32 4 tiles
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.s\n zero {za}\n fdup z0.s, #1.0\n fdup z1.s, #0.5\n"
     "mov x9, %0\n"
     "1:\n" REP8("fmopa za0.s, p0/m, p0/m, z0.s, z1.s\n fmopa za1.s, p0/m, p0/m, z0.s, z1.s\n fmopa za2.s, p0/m, p0/m, z0.s, z1.s\n fmopa za3.s, p0/m, p0/m, z0.s, z1.s\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("FMOPA za.s f32 (4 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*32.0));
  // UMOPA za.s u16 2-way (SME2 / I16I32) 4 tiles
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
     "mov x9, %0\n"
     "1:\n" REP8("umopa za0.s, p0/m, p0/m, z0.h, z1.h\n umopa za1.s, p0/m, p0/m, z0.h, z1.h\n umopa za2.s, p0/m, p0/m, z0.h, z1.h\n umopa za3.s, p0/m, p0/m, z0.h, z1.h\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("UMOPA za.s u16 2-way (4 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*32.0));
  // UMOPA za.s u8 4-way 4 tiles
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.b\n zero {za}\n dup z0.b, #3\n dup z1.b, #5\n"
     "mov x9, %0\n"
     "1:\n" REP8("umopa za0.s, p0/m, p0/m, z0.b, z1.b\n umopa za1.s, p0/m, p0/m, z0.b, z1.b\n umopa za2.s, p0/m, p0/m, z0.b, z1.b\n umopa za3.s, p0/m, p0/m, z0.b, z1.b\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("UMOPA za.s u8 4-way (4 tiles): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*32.0));
  // streaming SVE add latency (dependent) and throughput
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n dup z0.d, #1\n dup z1.d, #3\n mov x9, %0\n"
     "1:\n" REP8("add z0.d, z0.d, z1.d\n") "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("SSVE add.d dependent: %.3f cycles/instr\n",(double)(c1-c0)/(N/8*8.0));
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n dup z0.d, #1\n dup z1.d, #3\n dup z2.d, #1\n dup z3.d, #1\n dup z4.d, #1\n dup z5.d, #1\n dup z6.d, #1\n dup z7.d, #1\n dup z8.d, #1\n mov x9, %0\n"
     "1:\n" REP8("add z0.d, z0.d, z1.d\n add z2.d, z2.d, z1.d\n add z3.d, z3.d, z1.d\n add z4.d, z4.d, z1.d\n add z5.d, z5.d, z1.d\n add z6.d, z6.d, z1.d\n add z7.d, z7.d, z1.d\n add z8.d, z8.d, z1.d\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("SSVE add.d 8 independent: %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // MOVA tile slice -> Z throughput
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n zero {za}\n mov w12, #0\n mov w13, #2\n mov w14, #4\n mov w15, #6\n mov x9, %0\n"
     "1:\n" REP8("mova z0.d, p0/m, za0h.d[w12, 0]\n mova z1.d, p0/m, za0h.d[w12, 1]\n mova z2.d, p0/m, za1h.d[w13, 0]\n mova z3.d, p0/m, za1h.d[w13, 1]\n mova z4.d, p0/m, za2h.d[w14, 0]\n mova z5.d, p0/m, za2h.d[w14, 1]\n mova z6.d, p0/m, za3h.d[w15, 0]\n mova z7.d, p0/m, za3h.d[w15, 1]\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","x12","x13","x14","x15","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("MOVA za->z (8 indep): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // EXT throughput
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n dup z1.d, #3\n dup z9.d, #3\n mov x9, %0\n"
     "1:\n" REP8("ext z0.b, z0.b, z1.b, #8\n ext z2.b, z2.b, z1.b, #16\n ext z3.b, z3.b, z1.b, #24\n ext z4.b, z4.b, z1.b, #32\n ext z5.b, z5.b, z1.b, #40\n ext z6.b, z6.b, z1.b, #48\n ext z7.b, z7.b, z1.b, #56\n ext z8.b, z8.b, z9.b, #8\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","memory","cc","v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31");
  c1=cyc(); printf("SSVE EXT (8 indep): %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  return 0;
}
