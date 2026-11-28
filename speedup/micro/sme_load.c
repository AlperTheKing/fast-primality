// Capacity of the SME2 units of the whole machine: a steady workload of k-limb products through the outer-product
// unit, to be started 1, 2, 3, ... times at once (each process reports its own cycles and wall time per product).
// It drives the prototype routines sme_build_toep8 and sme_mul_b_bench of ../neon-ilp/micro_bench/proto_sme_nobr.S.
// Build (from this folder):
//   cc -O2 -march=armv9-a+sme2+sme-i16i64 -c ../neon-ilp/micro_bench/proto_sme_nobr.S -o proto_sme_nobr.o
//   cc -O2 -march=armv9-a+sme2+sme-i16i64 sme_load.c proto_sme_nobr.o -o sme_load
// Run: ./sme_load K ITERATIONS    (the stored results used K = 64 and 6000000 iterations per process)
// Results of 27 Nov 2026: sme_load_results.txt.
// Steady SME workload: repeated k-limb Mapping-B products inside streaming mode (Neon's prototype object).
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <libproc.h>
#include <unistd.h>
#include <time.h>
#include <pthread.h>
static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
extern void sme_build_toep8(uint16_t *dst, const uint64_t *b_padded, size_t k);
extern void sme_mul_b_bench(uint64_t *out, const uint64_t *a_padded, const uint16_t *b_toep, size_t k, size_t iters);
int main(int argc, char **argv) {
    int k = argc > 1 ? atoi(argv[1]) : 64;
    long iters = argc > 2 ? atol(argv[2]) : 2000000;
    int qos = argc > 3 ? atoi(argv[3]) : 0;   // 1 = user-interactive (P cores), 2 = background (E cores)
    if (qos == 1) pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
    if (qos == 2) pthread_set_qos_class_self_np(QOS_CLASS_BACKGROUND, 0);
    int pad = 64;
    size_t sz_a = (((k + 2*pad) * 8 + 255) & ~255ULL), sz_b = (((k + 32) * 8 + 255) & ~255ULL);
    size_t sz_t = (((k/2 + 2) * 64 + 255) & ~255ULL), sz_o = (((2*k + 16) * 8 + 255) & ~255ULL);
    uint64_t *a_buf = aligned_alloc(256, sz_a), *b_buf = aligned_alloc(256, sz_b), *out = aligned_alloc(256, sz_o);
    uint16_t *b_toep = aligned_alloc(256, sz_t);
    memset(a_buf, 0, sz_a); memset(b_buf, 0, sz_b); memset(out, 0, sz_o);
    uint64_t *a = a_buf + pad, *b = b_buf + 8;
    for (int i = 0; i < k; i++) { a[i] = ((uint64_t)random() << 33) ^ ((uint64_t)random() << 1) ^ i; b[i] = ((uint64_t)random() << 33) ^ ((uint64_t)random() << 1) ^ (7*i+3); }
    sme_build_toep8(b_toep, b, k);
    sme_mul_b_bench(out, a, b_toep, k, 1000);
    uint64_t c0 = cyc(); double t0 = now();
    sme_mul_b_bench(out, a, b_toep, k, iters);
    uint64_t c1 = cyc(); double t1 = now();
    printf("k=%d iters=%ld cycles/mul=%.1f wall_ns/mul=%.1f wall=%.2fs\n", k, iters, (double)(c1-c0)/iters, 1e9*(t1-t0)/iters, t1-t0);
    return 0;
}
