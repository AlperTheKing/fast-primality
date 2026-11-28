// SME2 micro-probe: rates of single instructions on one core, and the capacity of the whole machine.
// Build (from this folder):
//   cc -O2 -c sme_probe.c -o sme_probe_c.o
//   cc -c -march=armv8.5-a+sme2+sme-i16i64+sme-f64f64 sme_probe.S -o sme_probe_s.o
//   cc sme_probe_c.o sme_probe_s.o -o sme_probe
// Usage: sme_probe single            rates on the current core (PROBE_QOS=bg selects background QoS)
//        sme_probe load N [iters]    N processes running the UMOPA loop at once
#include <libproc.h>
#include <pthread.h>
#include <pthread/qos.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

uint64_t probe_svl_bytes(void);
void probe_umopa_tp(uint64_t);
void probe_umopa_lat(uint64_t);
void probe_fmopa_tp(uint64_t);
void probe_sve_add_tp(uint64_t);
void probe_sve_add_lat(uint64_t);
void probe_smstart_stop(uint64_t);
void probe_mul_tp(uint64_t);
void probe_mul_lat(uint64_t);

static uint64_t cycles_now(void) {
    struct rusage_info_v4 ri;
    if (proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri)) return 0;
    return ri.ri_cycles;
}

static uint64_t ns_now(void) { return clock_gettime_nsec_np(CLOCK_UPTIME_RAW); }

static void measure(const char *name, void (*fn)(uint64_t), uint64_t iters, unsigned ops_per_iter) {
    uint64_t best_c = UINT64_MAX, best_ns = UINT64_MAX;
    fn(iters / 8 + 1); // warm-up
    for (int rep = 0; rep < 9; rep++) {
        uint64_t c0 = cycles_now(), t0 = ns_now();
        fn(iters);
        uint64_t t1 = ns_now(), c1 = cycles_now();
        if (c1 - c0 < best_c) best_c = c1 - c0;
        if (t1 - t0 < best_ns) best_ns = t1 - t0;
    }
    double ops = (double)iters * ops_per_iter;
    printf("%-34s %8.3f cycles/op  %8.4f ns/op  (%.2f GHz implied)\n", name, best_c / ops, best_ns / ops,
           (double)best_c / (double)best_ns);
}

int main(int argc, char **argv) {
    const char *q = getenv("PROBE_QOS");
    int background = q && !strcmp(q, "bg");
    pthread_set_qos_class_self_np(background ? QOS_CLASS_BACKGROUND : QOS_CLASS_USER_INTERACTIVE, 0);
    if (argc >= 2 && !strcmp(argv[1], "single")) {
        printf("QoS: %s\n", background ? "background (lowest core tier)" : "user-interactive (highest core tier)");
        printf("streaming vector length: %llu bytes\n", (unsigned long long)probe_svl_bytes());
        measure("scalar mul, 8 independent", probe_mul_tp, 20000000, 8);
        measure("scalar mul, dependent chain", probe_mul_lat, 10000000, 8);
        measure("UMOPA u16->u64, 8 tiles", probe_umopa_tp, 20000000, 8);
        measure("UMOPA u16->u64, one tile (chain)", probe_umopa_lat, 10000000, 8);
        measure("FMOPA f64, 8 tiles", probe_fmopa_tp, 20000000, 8);
        measure("streaming SVE add, 8 independent", probe_sve_add_tp, 20000000, 8);
        measure("streaming SVE add, chain", probe_sve_add_lat, 10000000, 8);
        measure("SMSTART+SMSTOP pair", probe_smstart_stop, 2000000, 1);
        return 0;
    }
    if (argc >= 3 && !strcmp(argv[1], "load")) {
        int n = atoi(argv[2]);
        uint64_t iters = argc >= 4 ? strtoull(argv[3], 0, 10) : 60000000ull;
        int go[2], back[2];
        if (n < 1 || n > 64 || pipe(go) || pipe(back)) return 2;
        for (int i = 0; i < n; i++) {
            pid_t pid = fork();
            if (pid == 0) {
                char b;
                close(go[1]);
                pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
                probe_umopa_tp(1000000); // warm-up
                if (read(go[0], &b, 1) < 0) _exit(3); // barrier: returns when the parent closes its end
                uint64_t t0 = ns_now();
                probe_umopa_tp(iters);
                uint64_t dt = ns_now() - t0;
                if (write(back[1], &dt, sizeof dt) != sizeof dt) _exit(4);
                _exit(0);
            }
        }
        close(go[0]);
        usleep(300000);
        close(go[1]); // release all children at once
        double total = 0, slowest = 0, fastest = 1e30;
        for (int i = 0; i < n; i++) {
            uint64_t dt;
            if (read(back[0], &dt, sizeof dt) != sizeof dt) return 5;
            double rate = (double)iters * 8 / (double)dt; // UMOPA per ns
            total += rate;
            if ((double)dt > slowest) slowest = (double)dt;
            if ((double)dt < fastest) fastest = (double)dt;
        }
        while (wait(0) > 0) {}
        printf("%2d processes: total %.3f UMOPA/ns, per process %.3f ns/UMOPA fastest, %.3f slowest\n", n, total,
               fastest / ((double)iters * 8), slowest / ((double)iters * 8));
        return 0;
    }
    fprintf(stderr, "usage: sme_probe single | load N [iters]\n");
    return 1;
}
