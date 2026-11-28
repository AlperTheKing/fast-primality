#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <libproc.h>
#include <unistd.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
#define REP8(x) x x x x x x x x
#define VC "v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31"
static uint8_t buf[1<<16] __attribute__((aligned(256)));
int main(void){
  const long N=20000000; uint64_t c0,c1;
  // SME2 multi-vector MOVA: 4 tile slices -> 4 z regs
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n zero {za}\n mov w12, #0\n mov w13, #4\n mov w14, #0\n mov w15, #4\n mov x9, %0\n"
     "1:\n" REP8("mova {z0.d-z3.d}, za0h.d[w12, 0:3]\n mova {z4.d-z7.d}, za1h.d[w13, 0:3]\n mova {z8.d-z11.d}, za2h.d[w14, 0:3]\n mova {z12.d-z15.d}, za3h.d[w15, 0:3]\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","x12","x13","x14","x15","memory","cc",VC);
  c1=cyc(); printf("MOVA x4 tile slices -> z: %.3f cycles/instr (%.3f per vector)\n",(double)(c1-c0)/(N/8*32.0),(double)(c1-c0)/(N/8*128.0));
  // vertical slices x4
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n zero {za}\n mov w12, #0\n mov w13, #4\n mov w14, #0\n mov w15, #4\n mov x9, %0\n"
     "1:\n" REP8("mova {z0.d-z3.d}, za0v.d[w12, 0:3]\n mova {z4.d-z7.d}, za1v.d[w13, 0:3]\n mova {z8.d-z11.d}, za2v.d[w14, 0:3]\n mova {z12.d-z15.d}, za3v.d[w15, 0:3]\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x9","x12","x13","x14","x15","memory","cc",VC);
  c1=cyc(); printf("MOVA x4 vertical slices -> z: %.3f cycles/instr (%.3f per vector)\n",(double)(c1-c0)/(N/8*32.0),(double)(c1-c0)/(N/8*128.0));
  // ZA array vectors x4 -> z (vgx4)
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n zero {za}\n mov w8, #0\n mov w9, #1\n mov w10, #2\n mov w11, #3\n mov x7, %0\n"
     "1:\n" REP8("mova {z0.d-z3.d}, za.d[w8, 0, vgx4]\n mova {z4.d-z7.d}, za.d[w9, 0, vgx4]\n mova {z8.d-z11.d}, za.d[w10, 0, vgx4]\n mova {z12.d-z15.d}, za.d[w11, 0, vgx4]\n")
     "subs x7, x7, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x7","x8","x9","x10","x11","memory","cc",VC);
  c1=cyc(); printf("MOVA x4 ZA array vectors -> z: %.3f cycles/instr (%.3f per vector)\n",(double)(c1-c0)/(N/8*32.0),(double)(c1-c0)/(N/8*128.0));
  // STR ZA array vector to memory
  c0=cyc();
  __asm__ volatile("smstart\n zero {za}\n mov w12, #0\n mov x10, %1\n mov x9, %0\n"
     "1:\n" REP8("str za[w12, 0], [x10]\n str za[w12, 1], [x10, #1, mul vl]\n str za[w12, 2], [x10, #2, mul vl]\n str za[w12, 3], [x10, #3, mul vl]\n str za[w12, 4], [x10, #4, mul vl]\n str za[w12, 5], [x10, #5, mul vl]\n str za[w12, 6], [x10, #6, mul vl]\n str za[w12, 7], [x10, #7, mul vl]\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8), "r"(buf) : "x9","x10","x12","memory","cc",VC);
  c1=cyc(); printf("STR ZA vector -> mem: %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // LD1D z from memory (streaming) throughput
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n mov x10, %1\n mov x9, %0\n"
     "1:\n" REP8("ld1d z0.d, p0/z, [x10]\n ld1d z1.d, p0/z, [x10, #1, mul vl]\n ld1d z2.d, p0/z, [x10, #2, mul vl]\n ld1d z3.d, p0/z, [x10, #3, mul vl]\n ld1d z4.d, p0/z, [x10, #4, mul vl]\n ld1d z5.d, p0/z, [x10, #5, mul vl]\n ld1d z6.d, p0/z, [x10, #6, mul vl]\n ld1d z7.d, p0/z, [x10, #7, mul vl]\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8), "r"(buf) : "x9","x10","memory","cc",VC);
  c1=cyc(); printf("LD1D z <- mem: %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // multi-vector LD1D x4
  c0=cyc();
  __asm__ volatile("smstart\n ptrue pn8.d\n mov x10, %1\n mov x9, %0\n"
     "1:\n" REP8("ld1d {z0.d-z3.d}, pn8/z, [x10]\n ld1d {z4.d-z7.d}, pn8/z, [x10, #4, mul vl]\n ld1d {z8.d-z11.d}, pn8/z, [x10, #8, mul vl]\n ld1d {z12.d-z15.d}, pn8/z, [x10, #12, mul vl]\n")
     "subs x9, x9, #1\n b.ne 1b\n smstop\n" :: "r"(N/8), "r"(buf) : "x9","x10","memory","cc",VC);
  c1=cyc(); printf("LD1D x4 z <- mem: %.3f cycles/instr (%.3f per vector)\n",(double)(c1-c0)/(N/8*32.0),(double)(c1-c0)/(N/8*128.0));
  // multi-vector ADD into ZA array (SME2: add za.d[w8,0,vgx4], {z0.d-z3.d})
  c0=cyc();
  __asm__ volatile("smstart\n zero {za}\n mov w8, #0\n mov w9, #4\n mov w10, #8\n mov w11, #12\n mov x7, %0\n"
     "1:\n" REP8("add za.d[w8, 0, vgx4], {z0.d-z3.d}\n add za.d[w9, 0, vgx4], {z4.d-z7.d}\n add za.d[w10, 0, vgx4], {z8.d-z11.d}\n add za.d[w11, 0, vgx4], {z12.d-z15.d}\n")
     "subs x7, x7, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x7","x8","x9","x10","x11","memory","cc",VC);
  c1=cyc(); printf("ADD za.d vgx4 += z x4: %.3f cycles/instr (%.3f per vector)\n",(double)(c1-c0)/(N/8*32.0),(double)(c1-c0)/(N/8*128.0));
  // SSVE multi-vector adds? (SME2 'add {z0.d-z3.d}, {z0.d-z3.d}, z4.d')
  c0=cyc();
  __asm__ volatile("smstart\n mov x7, %0\n"
     "1:\n" REP8("add {z0.d-z3.d}, {z0.d-z3.d}, z15.d\n add {z4.d-z7.d}, {z4.d-z7.d}, z15.d\n add {z8.d-z11.d}, {z8.d-z11.d}, z15.d\n add {z16.d-z19.d}, {z16.d-z19.d}, z15.d\n")
     "subs x7, x7, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x7","memory","cc",VC);
  c1=cyc(); printf("SSVE add x4 (multi-vector): %.3f cycles/instr (%.3f per vector)\n",(double)(c1-c0)/(N/8*32.0),(double)(c1-c0)/(N/8*128.0));
  // SSVE lsr, and, tbl throughput
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.d\n mov x7, %0\n"
     "1:\n" REP8("lsr z0.d, z8.d, #16\n lsr z1.d, z9.d, #16\n lsr z2.d, z10.d, #16\n lsr z3.d, z11.d, #16\n and z4.d, z4.d, #0xffff\n and z5.d, z5.d, #0xffff\n and z6.d, z6.d, #0xffff\n and z7.d, z7.d, #0xffff\n")
     "subs x7, x7, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x7","memory","cc",VC);
  c1=cyc(); printf("SSVE lsr/and indep: %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  c0=cyc();
  __asm__ volatile("smstart\n ptrue p0.h\n mov x7, %0\n"
     "1:\n" REP8("tbl z0.h, {z8.h}, z16.h\n tbl z1.h, {z9.h}, z16.h\n tbl z2.h, {z10.h}, z16.h\n tbl z3.h, {z11.h}, z16.h\n tbl z4.h, {z12.h}, z16.h\n tbl z5.h, {z13.h}, z16.h\n tbl z6.h, {z14.h}, z16.h\n tbl z7.h, {z15.h}, z16.h\n")
     "subs x7, x7, #1\n b.ne 1b\n smstop\n" :: "r"(N/8) : "x7","memory","cc",VC);
  c1=cyc(); printf("SSVE tbl.h indep: %.3f cycles/instr\n",(double)(c1-c0)/(N/8*64.0));
  // UMOPA with z regs being rewritten by loads (mixed load+umopa)
  return 0;
}
