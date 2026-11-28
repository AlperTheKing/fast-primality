/* Bounds test of the GMP 6.3.0 entry points used by neon-kernel, with the buffer sizes the
 * kernel relies on.  Every buffer is placed flush against an inaccessible page: first with its
 * END at the guard page (detects reads/writes past the documented size), then with its START
 * right after a guard page (detects accesses before the buffer).  A SIGSEGV/SIGBUS is reported
 * with the name of the call under test and the exit status is nonzero.
 *
 * cc -O1 guard_pages.c $(pkg-config --cflags --libs gmp) -o guard_pages
 */
#include <gmp.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
mp_limb_t __gmpn_redc_2(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
void __gmpn_redc_n(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
mp_size_t __gmpn_binvert_itch(mp_size_t);
mp_limb_t __gmpn_invert_limb(mp_limb_t);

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
static int mode; /* 0: end at guard page, 1: start after guard page */

static uint64_t rng_state = 0x9E3779B97F4A7C15ull;
static uint64_t rnd64(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

/* n limbs flush against a PROT_NONE page (never freed; the process is short-lived). */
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
    if (mode == 0) return (mp_ptr)(base + (data_pages + 1) * pagesz - bytes);
    return (mp_ptr)(base + pagesz);
}

static void fill(mp_ptr p, size_t n) { for (size_t i = 0; i < n; i++) p[i] = rnd64(); }

static long calls = 0;

static void run_size(mp_size_t n) {
    current_n = n;
    mp_ptr m = galloc(n), up = galloc(2 * n), rp = galloc(n), x = galloc(n), t = galloc(2 * n);
    mp_ptr mip = galloc(2), sc2 = galloc(__gmpn_binvert_itch(2));
    fill(m, n); m[0] |= 1; m[n - 1] |= (mp_limb_t)1 << 63;
    if (rnd64() & 1) for (mp_size_t i = 0; i < n; i++) m[i] = ~(mp_limb_t)0;

    current = "binvert(n=2)";
    __gmpn_binvert(mip, m, 2, sc2);
    mip[0] = -mip[0]; mip[1] = ~mip[1];
    calls++;

    for (int rep = 0; rep < 4; rep++) {
        fill(x, n);
        if (rep == 1) for (mp_size_t i = 0; i < n; i++) x[i] = ~(mp_limb_t)0;

        current = "mpn_sqr(rp[2n], x[n])";
        mpn_sqr(t, x, n); calls++;

        current = "redc_1(rp[n], up[2n], m[n])";
        memcpy(up, t, 2 * n * sizeof(mp_limb_t));
        mp_limb_t cy1 = __gmpn_redc_1(rp, up, m, n, mip[0]); calls++;
        mp_ptr r1 = galloc(n); memcpy(r1, rp, n * sizeof(mp_limb_t));

        current = "redc_2(rp[n], up[2n], m[n], mip[2])";
        memcpy(up, t, 2 * n * sizeof(mp_limb_t));
        mp_limb_t cy2 = __gmpn_redc_2(rp, up, m, n, mip); calls++;
        current = "compare redc_1/redc_2";
        if (cy1 != cy2 || mpn_cmp(r1, rp, n) != 0) { printf("MISMATCH redc_1 vs redc_2 n=%ld\n", (long)n); exit(4); }

        current = "sub_n(rp == s1)";
        if (cy2) mpn_sub_n(rp, rp, m, n);
        calls++;

        if (n >= 9) {
            mp_size_t itch = __gmpn_binvert_itch(n);
            mp_ptr ip = galloc(n), sc = galloc(itch);
            current = "binvert(rp[n], m[n], scratch[binvert_itch(n)])";
            __gmpn_binvert(ip, m, n, sc); calls++;
            /* canonical input for redc_n: reduce x below m first */
            mp_ptr xc = galloc(n), q = galloc(1), tt = galloc(2 * n), rn = galloc(n);
            current = "tdiv_qr(q[1], r[n], num[n], d[n])";
            mpn_tdiv_qr(q, xc, 0, x, n, m, n); calls++;
            current = "mpn_sqr (canonical)";
            mpn_sqr(tt, xc, n); calls++;
            current = "redc_n(rp[n], up[2n], m[n], ip[n])";
            __gmpn_redc_n(rn, tt, m, n, ip); calls++;
            current = "redc_1 on the same canonical square";
            mp_ptr tt2 = galloc(2 * n), r3 = galloc(n);
            mpn_sqr(tt2, xc, n);
            mp_limb_t c3 = __gmpn_redc_1(r3, tt2, m, n, mip[0]);
            if (c3) mpn_sub_n(r3, r3, m, n);
            if (mpn_cmp(r3, m, n) >= 0) mpn_sub_n(r3, r3, m, n);
            current = "compare redc_n/redc_1";
            if (mpn_cmp(r3, rn, n) != 0) { printf("MISMATCH redc_n vs redc_1 n=%ld\n", (long)n); exit(4); }
            calls += 2;
        }

        mp_limb_t b = rnd64() | ((mp_limb_t)1 << 63);
        mp_ptr d = galloc(n + 1);
        current = "mul_1(rp[n], x[n])";
        d[n] = mpn_mul_1(d, x, n, b); calls++;
        current = "sub_n(dst+1, dst+1, m, n)";
        if (d[n] > m[n - 1]) mpn_sub_n(d + 1, d + 1, m, n);
        current = "submul_1(rp[n], m[n])";
        mp_limb_t qh = d[n] / 2;
        mp_limb_t bw = mpn_submul_1(d, m, n, qh); calls++;
        (void)bw;
        current = "copyi(rp[n], s[n])";
        mpn_copyi(rp, d, n); calls++;
        current = "cmp(a[n], b[n])";
        (void)mpn_cmp(rp, d, n); calls++;

        mp_ptr num = galloc(n + 1), q2 = galloc(2), r2 = galloc(n);
        memset(num, 0, (n + 1) * sizeof(mp_limb_t)); num[n] = 1;
        current = "tdiv_qr(q[2], r[n], num[n+1], d[n])";
        mpn_tdiv_qr(q2, r2, 0, num, n + 1, m, n); calls++;
    }
}

int main(void) {
    pagesz = (size_t)sysconf(_SC_PAGESIZE);
    signal(SIGSEGV, on_fault);
    signal(SIGBUS, on_fault);
    printf("page size %zu, gmp %s\n", pagesz, gmp_version);
    for (mode = 0; mode < 2; mode++) {
        current_mode = mode;
        for (mp_size_t n = 2; n <= 130; n++) run_size(n);
        mp_size_t big[] = {131, 160, 200, 255, 256, 257, 300, 384, 400, 511, 512, 513, 600, 1024, 2048};
        for (size_t i = 0; i < sizeof big / sizeof big[0]; i++) run_size(big[i]);
        printf("mode %s: no fault, %ld calls so far\n", mode ? "start-guard" : "end-guard", calls);
        fflush(stdout);
    }
    current = "invert_limb";
    volatile mp_limb_t v = __gmpn_invert_limb(((mp_limb_t)1 << 63) + 1);
    (void)v;
    /* self-test of the guard itself: touching one limb past the end must fault */
    printf("self-test: reading one limb past an end-guarded buffer must fault next\n");
    fflush(stdout);
    mode = 0; current_mode = 0; current = "SELFTEST (expected fault)";
    mp_ptr p = galloc(8);
    volatile mp_limb_t z = p[8];
    (void)z;
    printf("SELFTEST FAILED: no fault\n");
    return 5;
}
