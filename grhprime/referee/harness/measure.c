#define _DARWIN_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#include <errno.h>
#include <libproc.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>
#include <gmp.h>
#include <flint/fmpz.h>

struct ref_counters {
    uint64_t cpu_ns;
    uint64_t cycles;
    uint64_t instructions;
};

int ref_read_counters(struct ref_counters *out) {
    struct rusage_info_v4 info;
    if (proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&info) != 0) {
        return -1;
    }
    struct timespec ts;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) != 0) {
        return -1;
    }
    out->cycles = info.ri_cycles;
    out->instructions = info.ri_instructions;
    out->cpu_ns = (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
    return 0;
}

int ref_getloadavg(double out[3]) {
    return getloadavg(out, 3);
}

__attribute__((noinline))
static void ref_call_leaf(void (*fn)(void *), void *ctx, volatile unsigned char *pad,
                          size_t sz, uintptr_t *sp_out,
                          struct ref_counters *before, struct ref_counters *after) {
    volatile uintptr_t marker = (uintptr_t)pad ^ (uintptr_t)sz;
    *sp_out = (uintptr_t)&marker;
    ref_read_counters(before);
    fn(ctx);
    ref_read_counters(after);
    pad[0] ^= (unsigned char)marker;
}

__attribute__((noinline))
void ref_run_at_offset(size_t offset, void (*fn)(void *), void *ctx, uintptr_t *sp_out,
                       struct ref_counters *before, struct ref_counters *after) {
    size_t sz = offset + 64;
    volatile unsigned char pad[sz];
    pad[0] = (unsigned char)offset;
    pad[sz - 1] = (unsigned char)(offset >> 8);
    ref_call_leaf(fn, ctx, pad, sz, sp_out, before, after);
    pad[sz - 1] ^= pad[0];
}

int ref_mpz_probab_prime_limbs(const uint64_t *limbs, size_t count, int reps) {
    mpz_t n;
    mpz_init(n);
    mpz_import(n, count, -1, sizeof(uint64_t), 0, 0, limbs);
    int r = mpz_probab_prime_p(n, reps);
    mpz_clear(n);
    return r;
}

void ref_flint_convert_bench(const uint64_t *limbs, size_t count,
                             int mode, int *verdict_out,
                             struct ref_counters *before,
                             struct ref_counters *after) {
    mpz_t m;
    mpz_init(m);
    mpz_import(m, count, -1, sizeof(uint64_t), 0, 0, limbs);
    if (mode == 0) {
        /* Pre-converted fmpz_is_probabprime (excludes fmpz_set_mpz/clear) */
        fmpz_t f;
        fmpz_init(f);
        fmpz_set_mpz(f, m);
        ref_read_counters(before);
        int r = fmpz_is_probabprime(f);
        ref_read_counters(after);
        *verdict_out = r;
        fmpz_clear(f);
    } else if (mode == 1) {
        /* Exact grh_flint_probable path: init + set_mpz + is_probabprime + clear */
        ref_read_counters(before);
        fmpz_t f;
        fmpz_init(f);
        fmpz_set_mpz(f, m);
        int r = fmpz_is_probabprime(f);
        fmpz_clear(f);
        ref_read_counters(after);
        *verdict_out = r;
    } else if (mode == 2) {
        /* Only init + set_mpz + clear */
        ref_read_counters(before);
        fmpz_t f;
        fmpz_init(f);
        fmpz_set_mpz(f, m);
        *verdict_out = (int)fmpz_sgn(f);
        fmpz_clear(f);
        ref_read_counters(after);
    } else if (mode == 3) {
        /* Pre-converted fmpz_is_probabprime_BPSW */
        fmpz_t f;
        fmpz_init(f);
        fmpz_set_mpz(f, m);
        ref_read_counters(before);
        int r = fmpz_is_probabprime_BPSW(f);
        ref_read_counters(after);
        *verdict_out = r;
        fmpz_clear(f);
    } else {
        /* Raw mpz_probab_prime_p(m, 24) */
        ref_read_counters(before);
        int r = mpz_probab_prime_p(m, 24);
        ref_read_counters(after);
        *verdict_out = r;
    }
    mpz_clear(m);
}

void ref_rqft_prescreen_bench(const uint64_t *limbs, size_t count,
                              int mode, int *res_out,
                              struct ref_counters *before,
                              struct ref_counters *after) {
    static int inited = 0;
    static mpz_t prod50k;
    static uint64_t word_prods[2048];
    static size_t n_word_prods = 0;
    if (!inited) {
        inited = 1;
        unsigned char is_p[50001];
        for (int i = 0; i <= 50000; i++) is_p[i] = 1;
        is_p[0] = is_p[1] = 0;
        for (int i = 2; i * i <= 50000; i++) {
            if (is_p[i]) {
                for (int j = i * i; j <= 50000; j += i) is_p[j] = 0;
            }
        }
        mpz_init_set_ui(prod50k, 1);
        uint64_t g = 1;
        for (int p = 3; p <= 50000; p += 2) {
            if (!is_p[p]) continue;
            if (g <= UINT64_MAX / (uint64_t)p) {
                g *= (uint64_t)p;
            } else {
                word_prods[n_word_prods++] = g;
                mpz_mul_ui(prod50k, prod50k, g);
                g = (uint64_t)p;
            }
        }
        word_prods[n_word_prods++] = g;
        mpz_mul_ui(prod50k, prod50k, g);
    }
    mpz_t n, g;
    mpz_init(n);
    mpz_init(g);
    mpz_import(n, count, -1, sizeof(uint64_t), 0, 0, limbs);
    if (mode == 0) {
        /* Single big gcd(n, prod50k) + perfect_square_p (as in src/rqft.rs) */
        ref_read_counters(before);
        mpz_gcd(g, n, prod50k);
        int bad = (mpz_cmp_ui(g, 1) != 0) || (mpz_perfect_square_p(n) != 0);
        ref_read_counters(after);
        *res_out = bad;
    } else {
        /* Word-chunked fdiv_ui + u64 gcd + perfect_square_p */
        ref_read_counters(before);
        int bad = 0;
        for (size_t i = 0; i < n_word_prods; i++) {
            uint64_t a = mpz_fdiv_ui(n, word_prods[i]);
            uint64_t b = word_prods[i];
            while (b != 0) { uint64_t t = a % b; a = b; b = t; }
            if (a != 1) { bad = 1; break; }
        }
        if (!bad && mpz_perfect_square_p(n) != 0) bad = 1;
        ref_read_counters(after);
        *res_out = bad;
    }
    mpz_clear(g);
    mpz_clear(n);
}

void ref_screen997_bench(const uint64_t *limbs, size_t count,
                         int do_poly, int *res_out,
                         struct ref_counters *before,
                         struct ref_counters *after) {
    static int inited = 0;
    static uint64_t word_prods[64];
    static size_t n_word_prods = 0;
    if (!inited) {
        inited = 1;
        unsigned char is_p[998];
        for (int i = 0; i <= 997; i++) is_p[i] = 1;
        is_p[0] = is_p[1] = 0;
        for (int i = 2; i * i <= 997; i++) {
            if (is_p[i]) {
                for (int j = i * i; j <= 997; j += i) is_p[j] = 0;
            }
        }
        uint64_t g = 1;
        for (int p = 3; p <= 997; p += 2) {
            if (!is_p[p]) continue;
            if (g <= UINT64_MAX / (uint64_t)p) {
                g *= (uint64_t)p;
            } else {
                word_prods[n_word_prods++] = g;
                g = (uint64_t)p;
            }
        }
        word_prods[n_word_prods++] = g;
    }
    mpz_t n, t;
    mpz_init(n);
    mpz_init(t);
    mpz_import(n, count, -1, sizeof(uint64_t), 0, 0, limbs);
    ref_read_counters(before);
    int bad = 0;
    for (size_t i = 0; i < n_word_prods; i++) {
        uint64_t a = mpz_fdiv_ui(n, word_prods[i]);
        uint64_t b = word_prods[i];
        while (b != 0) { uint64_t tmp = a % b; a = b; b = tmp; }
        if (a != 1) { bad = 1; break; }
    }
    if (!bad && mpz_perfect_square_p(n) != 0) bad = 1;
    if (!bad && do_poly) {
        mpz_mul_2exp(t, n, 3);
        mpz_add_ui(t, t, 1);
        if (mpz_perfect_square_p(t) != 0) bad = 1;
        if (!bad && (limbs[0] & 7) == 1) {
            mpz_mul_2exp(t, n, 4);
            mpz_add_ui(t, t, 9);
            if (mpz_perfect_square_p(t) != 0) bad = 1;
        }
    }
    ref_read_counters(after);
    *res_out = bad;
    mpz_clear(t);
    mpz_clear(n);
}

void ref_rqft_pairscreen_bench(const uint64_t *n_limbs, size_t n_len,
                               const uint64_t *b_limbs, size_t b_len,
                               const uint64_t *c_limbs, size_t c_len,
                               int mode, int *res_out,
                               struct ref_counters *before,
                               struct ref_counters *after) {
    mpz_t n, b, c, d, q, g, t;
    mpz_init(n); mpz_init(b); mpz_init(c);
    mpz_init(d); mpz_init(q); mpz_init(g); mpz_init(t);
    mpz_import(n, n_len, -1, sizeof(uint64_t), 0, 0, n_limbs);
    mpz_import(b, b_len, -1, sizeof(uint64_t), 0, 0, b_limbs);
    mpz_import(c, c_len, -1, sizeof(uint64_t), 0, 0, c_limbs);

    ref_read_counters(before);
    if (mode == 0) {
        /* As in src/rqft.rs: always computes b^2+4c, jacobi(D,n), jacobi(n-c,n), AND gcd(b,n) */
        mpz_mul(d, b, b);
        mpz_mul_2exp(t, c, 2);
        mpz_add(d, d, t);
        int ds = mpz_jacobi(d, n);
        mpz_sub(q, n, c);
        int qs = mpz_jacobi(q, n);
        mpz_gcd(g, b, n);
        if (mpz_cmp_ui(g, 1) != 0 || qs == 0 || (ds == 0 && (mpz_gcd(g, d, n), mpz_cmp(g, n) != 0))) {
            *res_out = -1;
        } else if (ds != -1 || qs != 1) {
            *res_out = 0;
        } else {
            *res_out = 1;
        }
    } else if (mode == 1) {
        /* Skip gcd(b, n) unless symbols qualify (explicitly allowed in rqft_spec.md 3.4) */
        mpz_mul(d, b, b);
        mpz_mul_2exp(t, c, 2);
        mpz_add(d, d, t);
        int ds = mpz_jacobi(d, n);
        mpz_sub(q, n, c);
        int qs = mpz_jacobi(q, n);
        if (qs == 0 || (ds == 0 && (mpz_gcd(g, d, n), mpz_cmp(g, n) != 0))) {
            *res_out = -1;
        } else if (ds != -1 || qs != 1) {
            *res_out = 0;
        } else {
            mpz_gcd(g, b, n);
            *res_out = (mpz_cmp_ui(g, 1) != 0) ? -1 : 1;
        }
    } else {
        /* Two-symbol trick (rqft_spec.md 5.9): (-c*b^2 mod n / n) eliminates gcd(b, n) completely! */
        mpz_mul(t, b, b);
        mpz_mul_2exp(d, c, 2);
        mpz_add(d, t, d);
        int ds = mpz_jacobi(d, n);
        mpz_sub(q, n, c);
        mpz_mul(q, q, t);
        mpz_mod(q, q, n);
        int qs = mpz_jacobi(q, n);
        if (qs == 0 || (ds == 0 && (mpz_gcd(g, d, n), mpz_cmp(g, n) != 0))) {
            *res_out = -1;
        } else if (ds != -1 || qs != 1) {
            *res_out = 0;
        } else {
            *res_out = 1;
        }
    }
    ref_read_counters(after);

    mpz_clear(t); mpz_clear(g); mpz_clear(q); mpz_clear(d);
    mpz_clear(c); mpz_clear(b); mpz_clear(n);
}
