#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <alloca.h>
#include <errno.h>
#include <fcntl.h>
#ifdef __APPLE__
#include <libproc.h>
#include <unistd.h>
#endif
#include <gmp.h>
#include <flint/fmpz.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>

_Static_assert(GMP_NUMB_BITS == 64 && sizeof(mp_limb_t) == 8 && sizeof(unsigned long) == 8,
               "the native interfaces require 64-bit limbs and unsigned long");
_Static_assert(sizeof(__mpz_struct) == 16 && offsetof(__mpz_struct, _mp_alloc) == 0 &&
               offsetof(__mpz_struct, _mp_size) == 4 && offsetof(__mpz_struct, _mp_d) == 8,
               "unsupported integer layout");

/* Rust opens /dev/null on missing standard descriptors before main. Capture
   the inherited state while a deliberate redirection to /dev/null is distinguishable. */
static int inherited_stdout;
__attribute__((constructor))
static void observe_stdout(void) {
    int flags;
    do {
        flags = fcntl(1, F_GETFD);
    } while (flags == -1 && errno == EINTR);
    inherited_stdout = flags >= 0;
}

int grh_stdout_was_open(void) {
    return inherited_stdout;
}

uint64_t grh_thread_ns(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts)) abort();
    return (uint64_t) ts.tv_sec * 1000000000 + ts.tv_nsec;
}

struct grh_counters {
    uint64_t cpu_ns, cycles, instructions;
};

static int process_counts(struct grh_counters *v) {
#ifdef __APPLE__
    struct rusage_info_v4 info;
    if (proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&info)) return -1;
    v->cycles = info.ri_cycles;
    v->instructions = info.ri_instructions;
    return 0;
#else
    (void)v;
    errno = ENOTSUP;
    return -1;
#endif
}

/* Both reads and the callback run with the padding in place. Keep its address
   observable across the call even under optimization. */
__attribute__((noinline))
int grh_measure(size_t offset, void (*call)(void *), void *ctx,
                struct grh_counters *before, struct grh_counters *after) {
    if (offset > 16384 || offset % 64) { errno = EINVAL; return -1; }
    volatile unsigned char *padding = alloca(offset + 16);
    padding[0] = 1;
    if (process_counts(before)) return -1;
    before->cpu_ns = grh_thread_ns();
    call(ctx);
    after->cpu_ns = grh_thread_ns();
    if (process_counts(after)) return -1;
    __asm__ volatile("" : : "r"(padding) : "memory");
    return 0;
}

int grh_flint_probable(mpz_srcptr n) {
    fmpz_t f;
    fmpz_init(f);
    fmpz_set_mpz(f, n);
    int result = fmpz_is_probabprime(f);
    fmpz_clear(f);
    return result;
}

uint64_t grh_process_ns(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts)) abort();
    return (uint64_t) ts.tv_sec * 1000000000 + ts.tv_nsec;
}
