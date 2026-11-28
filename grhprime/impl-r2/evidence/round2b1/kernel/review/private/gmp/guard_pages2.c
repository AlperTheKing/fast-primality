/* Supplement to guard_pages.c: the GMP calls of Modulus::new and of the final reduction of
 * pow_limb, with the exact sizes and operand shapes the kernel uses, each buffer flush against
 * a PROT_NONE page (mode 0: end at the guard, mode 1: start after the guard).
 *   - mpn_mul_1(m[k], n[k], k, scale)          : M = scale * N, N unnormalized
 *   - mpn_tdiv_qr(q[2], r[k], 0, num[k+1], k+1, M[k], k) : B^k mod M (normalized and shift1 M)
 *   - mpn_tdiv_qr(q[1], r[k], 0, x[k], k, N[k], k)       : x mod N, N unnormalized, x < scale*N
 *   - mpn_binvert(ip[k], M[k], k, scratch[binvert_itch(k)])
 * Values are checked too (q*N + r == x, r < N) with mpz.
 * cc -O1 guard_pages2.c $(pkg-config --cflags --libs gmp) -o guard_pages2
 */
#include <gmp.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
mp_size_t __gmpn_binvert_itch(mp_size_t);
mp_size_t __gmpn_mulmod_bnm1_next_size(mp_size_t);

static const char *volatile current = "startup";
static volatile long current_n = 0;
static volatile int current_mode = 0;
static void on_fault(int sig) {
    char buf[256];
    int len = snprintf(buf, sizeof buf, "FAULT signal %d in %s n=%ld mode=%s\n", sig, current, current_n,
                       current_mode ? "start-guard" : "end-guard");
    write(1, buf, (size_t)len);
    _exit(2);
}
static size_t pagesz;
static int mode;
static uint64_t st = 0x243F6A8885A308D3ull;
static uint64_t rnd64(void) {
    uint64_t z = (st += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
static void *maps[64];
static size_t mapsz[64];
static int nmaps = 0;
static mp_ptr galloc(size_t n) {
    size_t bytes = n * sizeof(mp_limb_t);
    size_t data_pages = (bytes + pagesz - 1) / pagesz;
    if (data_pages == 0) data_pages = 1;
    size_t total = (data_pages + 2) * pagesz;
    unsigned char *base = mmap(NULL, total, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
    if (base == MAP_FAILED) { perror("mmap"); exit(3); }
    if (mprotect(base, pagesz, PROT_NONE) || mprotect(base + (data_pages + 1) * pagesz, pagesz, PROT_NONE)) {
        perror("mprotect"); exit(3);
    }
    memset(base + pagesz, 0xA5, data_pages * pagesz);
    maps[nmaps] = base; mapsz[nmaps] = total; nmaps++;
    if (mode == 0) return (mp_ptr)(base + (data_pages + 1) * pagesz - bytes);
    return (mp_ptr)(base + pagesz);
}
static void gfree_all(void) { for (int i = 0; i < nmaps; i++) munmap(maps[i], mapsz[i]); nmaps = 0; }

static long calls = 0, fails = 0;

static void one(mp_size_t k, int shape) {
    current_n = k;
    mp_ptr n = galloc(k), m = galloc(k), num = galloc(k + 1), q2 = galloc(2), r = galloc(k);
    mp_ptr x = galloc(k), q1 = galloc(1), r1 = galloc(k), ip = galloc(k);
    for (mp_size_t i = 0; i < k; i++) n[i] = rnd64();
    switch (shape) {
    case 0: n[k - 1] = 1; break;                                  /* scale ~ 2^63 */
    case 1: n[k - 1] = rnd64() >> (1 + rnd64() % 63); if (!n[k-1]) n[k-1] = 1; break;
    case 2: n[k - 1] = 0x5555555555555555ull; n[k - 2] = 0x5555555555555554ull; break; /* scale 3 */
    case 3: n[k - 1] = 0x5555555555555555ull; n[k - 2] = 0x5555555555555555ull; break; /* shift1 low edge */
    case 4: n[k - 1] = 0x7fffffffffffffffull; for (mp_size_t i = 0; i < k - 1; i++) n[i] = ~0ull; break;
    default: n[k - 1] |= 1ull << 63; break;
    }
    n[0] |= 1;
    /* scale exactly as Modulus::new */
    mp_limb_t scale = 1;
    int shift1 = 0;
    if (!(n[k - 1] >> 63)) {
        unsigned __int128 d2 = ((unsigned __int128)n[k - 1] << 64) | n[k - 2];
        unsigned __int128 c = (~(unsigned __int128)0) / (d2 + 1);
        if (c >= 3) scale = (mp_limb_t)((c & 1) ? c : c - 1); else shift1 = 1;
    }
    current = "mul_1(m[k], n[k], k, scale)";
    mp_limb_t cy = mpn_mul_1(m, n, k, scale); calls++;
    if (cy != 0 || !(shift1 || (m[k - 1] >> 63)) || !(m[0] & 1)) { printf("BAD SCALE k=%ld shape=%d\n", (long)k, shape); fails++; }
    current = "tdiv_qr(q[2], r[k], 0, num[k+1], k+1, M[k], k)";
    memset(num, 0, (k + 1) * sizeof(mp_limb_t)); num[k] = 1;
    mpn_tdiv_qr(q2, r, 0, num, k + 1, m, k); calls++;
    if (k >= 9) {
        mp_size_t itch = __gmpn_binvert_itch(k);
        mp_ptr sc = galloc(itch);
        current = "binvert(ip[k], M[k], k, scratch[itch])";
        __gmpn_binvert(ip, m, k, sc); calls++;
    }
    /* x < M = scale * N with nonzero top limb, reduced mod N with a 1-limb quotient */
    for (int rep = 0; rep < 3; rep++) {
        mp_limb_t qq = scale > 1 ? rnd64() % scale : 0;
        mp_ptr t = galloc(k + 1);
        t[k] = mpn_mul_1(t, n, k, qq);
        mp_limb_t rr[1]; (void)rr;
        /* x = qq*N + (random < N) as k limbs (qq < scale so no overflow) */
        mp_ptr rem = galloc(k), qd = galloc(1);
        for (mp_size_t i = 0; i < k; i++) x[i] = rnd64();
        current = "tdiv_qr(q[1], r[k], 0, rnd[k], k, N[k], k) (setup)";
        mpn_tdiv_qr(qd, rem, 0, x, k, n, k);
        mp_limb_t c2 = mpn_add_n(x, t, rem, k);
        if (c2 || t[k]) { /* skip if it overflowed k limbs (can only happen with qq near scale) */ continue; }
        current = "tdiv_qr(q[1], r[k], 0, x[k], k, N[k], k)";
        mpn_tdiv_qr(q1, r1, 0, x, k, n, k); calls++;
        /* check q1*N + r1 == x and r1 < N */
        mp_ptr chk = galloc(k + 1);
        chk[k] = mpn_mul_1(chk, n, k, q1[0]);
        mp_limb_t c3 = mpn_add_n(chk, chk, r1, k);
        if (c3 || chk[k] || mpn_cmp(chk, x, k) != 0 || mpn_cmp(r1, n, k) >= 0 || q1[0] != qq) {
            printf("BAD tdiv_qr value k=%ld shape=%d\n", (long)k, shape); fails++;
        }
    }
    gfree_all();
}

int main(void) {
    pagesz = (size_t)sysconf(_SC_PAGESIZE);
    signal(SIGSEGV, on_fault);
    signal(SIGBUS, on_fault);
    printf("page size %zu, gmp %s\n", pagesz, gmp_version);
    for (mode = 0; mode < 2; mode++) {
        current_mode = mode;
        for (mp_size_t k = 2; k <= 140; k++)
            for (int s = 0; s < 6; s++) one(k, s);
        mp_size_t big[] = {200, 255, 256, 257, 384, 511, 512, 513, 600, 1024, 2048};
        for (size_t i = 0; i < sizeof big / sizeof big[0]; i++)
            for (int s = 0; s < 6; s++) one(big[i], s);
        printf("mode %s: no fault, %ld calls so far, value failures %ld\n", mode ? "start-guard" : "end-guard", calls, fails);
        fflush(stdout);
    }
    /* ASSERT_ALWAYS(2*n > rn) inside mpn_redc_n, for every n the kernel may pass (60..200000) */
    long bad = 0, maxratio_n = 0;
    double maxratio = 0;
    for (mp_size_t nn = 9; nn <= 200000; nn++) {
        mp_size_t rn = __gmpn_mulmod_bnm1_next_size(nn);
        if (!(2 * nn > rn) || rn < nn) bad++;
        double ratio = (double)rn / nn;
        if (ratio > maxratio) { maxratio = ratio; maxratio_n = nn; }
    }
    printf("mulmod_bnm1_next_size: n = 9..200000, violations of n <= rn < 2n: %ld, max rn/n = %.4f at n = %ld\n", bad, maxratio, maxratio_n);
    /* self-test of the guard */
    printf("self-test: reading one limb past an end-guarded buffer must fault next\n");
    fflush(stdout);
    mode = 0; current_mode = 0; current = "SELFTEST (expected fault)";
    mp_ptr p = galloc(8);
    volatile mp_limb_t z = p[8];
    (void)z;
    printf("SELFTEST FAILED: no fault\n");
    return 5;
}
