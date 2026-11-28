/* probe_sched.c -- scheduling probe used to design the measurement protocol (not a result by itself).
 * Times a fixed mpz_powm repeatedly and prints, per call: thread-CPU time, wall time, retired instructions
 * and cycles (proc_pid_rusage, RUSAGE_INFO_V4; the process is single-threaded), so that one can see
 *  (a) the CPU share this thread gets on the loaded machine,
 *  (b) whether CPU time per call is bimodal (performance cores versus efficiency cores),
 *  (c) the cost of the clock call itself.
 * usage: probe_sched QOS REPS BITS     QOS: 0 default, 1 user-initiated, 2 user-interactive */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>
#include <libproc.h>
#include <gmp.h>
#include <pthread.h>
#include <pthread/qos.h>

static double cpu_now(void) { struct timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static double wall_now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void counters(unsigned long long *ins, unsigned long long *cyc) {
    struct rusage_info_v4 ri; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri);
    *ins = ri.ri_instructions; *cyc = ri.ri_cycles;
}
typedef struct { double cpu, wall; unsigned long long ins, cyc; } samp;
static int cmps(const void *a, const void *b) { double x = ((const samp *)a)->cpu, y = ((const samp *)b)->cpu; return (x > y) - (x < y); }

int main(int argc, char **argv) {
    int qos = argc > 1 ? atoi(argv[1]) : 0;
    int reps = argc > 2 ? atoi(argv[2]) : 300;
    int bits = argc > 3 ? atoi(argv[3]) : 2048;
    if (qos == 1) pthread_set_qos_class_self_np(QOS_CLASS_USER_INITIATED, 0);
    if (qos == 2) pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
    gmp_randstate_t rs; gmp_randinit_default(rs); gmp_randseed_ui(rs, 1);
    mpz_t n, b, e, r; mpz_inits(n, b, e, r, NULL);
    mpz_urandomb(n, rs, bits); mpz_setbit(n, bits - 1); mpz_setbit(n, 0);
    mpz_urandomm(b, rs, n); mpz_sub_ui(e, n, 1); mpz_fdiv_q_2exp(e, e, 1);
    double c0 = cpu_now(); for (int i = 0; i < 100000; i++) (void)cpu_now(); double c1 = cpu_now();
    unsigned long long i0, y0, i1, y1;
    double c2 = cpu_now(); for (int i = 0; i < 20000; i++) counters(&i0, &y0); double c3 = cpu_now();
    printf("clock call: %.1f ns; proc_pid_rusage call: %.1f ns\n", (c1 - c0) / 100000 * 1e9, (c3 - c2) / 20000 * 1e9);
    samp *t = malloc(sizeof(samp) * reps);
    double w0 = wall_now(), cc0 = cpu_now();
    for (int i = 0; i < reps; i++) {
        counters(&i0, &y0); double wa = wall_now(), a = cpu_now();
        mpz_powm(r, b, e, n);
        t[i].cpu = cpu_now() - a; t[i].wall = wall_now() - wa; counters(&i1, &y1); t[i].ins = i1 - i0; t[i].cyc = y1 - y0;
    }
    double w1 = wall_now(), cc1 = cpu_now();
    printf("qos=%d bits=%d reps=%d cpu=%.3fs wall=%.3fs share=%.1f%%\n", qos, bits, reps, cc1 - cc0, w1 - w0, 100 * (cc1 - cc0) / (w1 - w0));
    qsort(t, reps, sizeof(samp), cmps);
    int idx[] = {0, reps / 10, reps / 4, reps / 2, 3 * reps / 4, 9 * reps / 10, reps - 1};
    const char *nm[] = {"min", "p10", "p25", "med", "p75", "p90", "max"};
    for (int k = 0; k < 7; k++) { samp s = t[idx[k]];
        printf("  %s cpu=%.4fms wall=%.3fms ins=%.3fM cyc=%.3fM  GHz=%.2f IPC=%.2f\n", nm[k], s.cpu * 1e3, s.wall * 1e3, s.ins / 1e6, s.cyc / 1e6,
               s.cyc / s.cpu / 1e9, (double)s.ins / s.cyc); }
    return 0;
}
