/*
 * brute_force.c -- reviewer's exhaustive count for one small n (independent of a4.c).
 *
 * Enumerates ALL z = x + yX of R = (Z/n)[X]/(X^2 - c), z != 0, and ALL b in [1, n-1],
 * and applies the acceptance conditions of PROOF.md section 3 literally:
 *   ring round   : (N(z)/n) = -1,  z^n = conj z,
 *                  N(z)^((n-1)/q^k) in <h_q> for every scalar anchor (odd power if q = 2),
 *                  (conj z / z)^((n+1)/q^k) in <h'_q> for every torus anchor (odd power if q = 2)
 *   scalar round : b^((n-1)/q^k) in <h_q> for every scalar anchor
 *
 * Usage: brute_force n c  [S q k h]...  [T q k hx hy]...
 * Output: jac_plus jac_zero jac_minus  H_total H_minus  ring_accepted  scalar_accepted
 * (jac_* count z != 0 by the Jacobi symbol of the norm; H_* count z with z^n = conj z among
 * all units / among those with symbol -1)
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t u64;
static u64 n;
static long c; /* reduced mod n below */
static u64 cm;

typedef struct { u64 x, y; } elt;

static inline elt rmul(elt a, elt b)
{
    elt r;
    r.x = (a.x * b.x % n + cm * (a.y * b.y % n)) % n;
    r.y = (a.x * b.y + a.y * b.x) % n;
    return r;
}
static elt rpow(elt a, u64 e)
{
    elt r = {1 % n, 0};
    while (e) {
        if (e & 1)
            r = rmul(r, a);
        a = rmul(a, a);
        e >>= 1;
    }
    return r;
}
static u64 mpow(u64 a, u64 e)
{
    u64 r = 1 % n;
    a %= n;
    while (e) {
        if (e & 1)
            r = r * a % n;
        a = a * a % n;
        e >>= 1;
    }
    return r;
}
static int jacobi(u64 a, u64 m)
{
    int r = 1;
    a %= m;
    while (a) {
        while (!(a & 1)) {
            a >>= 1;
            if ((m & 7) == 3 || (m & 7) == 5)
                r = -r;
        }
        u64 t = a; a = m; m = t;
        if ((a & 3) == 3 && (m & 3) == 3)
            r = -r;
        a %= m;
    }
    return m == 1 ? r : 0;
}
static u64 minv(u64 a)
{
    /* extended Euclid; a must be a unit */
    int64_t t = 0, nt = 1, r = (int64_t)n, nr = (int64_t)(a % n);
    while (nr) {
        int64_t q = r / nr, tmp = t - q * nt;
        t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (r != 1) return 0;
    return (u64)(t < 0 ? t + (int64_t)n : t);
}

#define MAXA 16
static int ns, nt;
static u64 sq[MAXA], sQ[MAXA], sh[MAXA];
static int32_t *stab[MAXA];        /* residue -> j + 1 */
static u64 tq[MAXA], tQ[MAXA];
static elt th[MAXA];
static u64 *tkeys[MAXA];           /* sorted keys x*n + y of h'^j, with parallel j */
static uint32_t *tj[MAXA];

static int cmp_idx(const void *a, const void *b, void *keys)
{
    (void)keys;
    return 0;
}
typedef struct { u64 key; uint32_t j; } kj;
static int cmp_kj(const void *a, const void *b)
{
    u64 x = ((const kj *)a)->key, y = ((const kj *)b)->key;
    return (x > y) - (x < y);
}
static long tlookup(int i, elt t)
{
    u64 key = t.x * n + t.y;
    long lo = 0, hi = (long)tQ[i] - 1;
    while (lo <= hi) {
        long mid = (lo + hi) / 2;
        if (tkeys[i][mid] == key)
            return tj[i][mid];
        if (tkeys[i][mid] < key) lo = mid + 1; else hi = mid - 1;
    }
    return -1;
}

int main(int argc, char **argv)
{
    (void)cmp_idx;
    if (argc < 3) {
        fprintf(stderr, "usage: brute_force n c [S q k h]... [T q k hx hy]...\n");
        return 2;
    }
    n = strtoull(argv[1], NULL, 10);
    c = strtol(argv[2], NULL, 10);
    cm = (u64)(((c % (long)n) + (long)n) % (long)n);
    for (int i = 3; i < argc;) {
        if (argv[i][0] == 'S') {
            u64 q = strtoull(argv[i + 1], NULL, 10);
            int k = atoi(argv[i + 2]);
            u64 Q = 1;
            for (int j = 0; j < k; j++) Q *= q;
            sq[ns] = q; sQ[ns] = Q; sh[ns] = strtoull(argv[i + 3], NULL, 10) % n;
            stab[ns] = calloc(n, sizeof(int32_t));
            u64 x = 1;
            for (u64 j = 0; j < Q; j++) {
                if (!stab[ns][x]) stab[ns][x] = (int32_t)(j + 1);
                x = x * sh[ns] % n;
            }
            ns++;
            i += 4;
        } else {
            u64 q = strtoull(argv[i + 1], NULL, 10);
            int k = atoi(argv[i + 2]);
            u64 Q = 1;
            for (int j = 0; j < k; j++) Q *= q;
            tq[nt] = q; tQ[nt] = Q;
            th[nt].x = strtoull(argv[i + 3], NULL, 10) % n;
            th[nt].y = strtoull(argv[i + 4], NULL, 10) % n;
            kj *tmp = malloc(sizeof(kj) * Q);
            elt x = {1, 0};
            for (u64 j = 0; j < Q; j++) {
                tmp[j].key = x.x * n + x.y; tmp[j].j = (uint32_t)j;
                x = rmul(x, th[nt]);
            }
            qsort(tmp, Q, sizeof(kj), cmp_kj);
            tkeys[nt] = malloc(sizeof(u64) * Q);
            tj[nt] = malloc(sizeof(uint32_t) * Q);
            for (u64 j = 0; j < Q; j++) { tkeys[nt][j] = tmp[j].key; tj[nt][j] = tmp[j].j; }
            free(tmp);
            nt++;
            i += 5;
        }
    }
    signed char *jac = malloc(n);
    for (u64 r = 0; r < n; r++)
        jac[r] = (signed char)jacobi(r, n);
    u64 jp = 0, jz = 0, jm = 0, Htot = 0, Hminus = 0, acc = 0;
    for (u64 x = 0; x < n; x++) {
        u64 x2 = x * x % n;
        for (u64 y = 0; y < n; y++) {
            if (!x && !y) continue;
            u64 nm = (x2 + n - cm * (y * y % n) % n) % n;
            int j = jac[nm];
            if (j == 0) { jz++; continue; }
            if (j > 0) jp++; else jm++;
            elt z = {x, y};
            elt zn = rpow(z, n);
            if (zn.x != x || zn.y != (n - y) % n) continue;
            Htot++;
            if (j > 0) continue;
            Hminus++;
            int ok = 1;
            for (int i = 0; i < ns && ok; i++) {
                u64 t = mpow(nm, (n - 1) / sQ[i]);
                int32_t jj = stab[i][t];
                if (!jj) ok = 0;
                else if (sq[i] == 2 && ((jj - 1) & 1) == 0) ok = 0;
            }
            if (ok && nt) {
                u64 inv = minv(nm);
                elt zc = {x, (n - y) % n};
                elt u = rmul(zc, zc);
                u.x = u.x * inv % n; u.y = u.y * inv % n;
                for (int i = 0; i < nt && ok; i++) {
                    elt t = rpow(u, (n + 1) / tQ[i]);
                    long jj = tlookup(i, t);
                    if (jj < 0) ok = 0;
                    else if (tq[i] == 2 && (jj & 1) == 0) ok = 0;
                }
            }
            acc += (u64)ok;
        }
    }
    u64 sacc = 0;
    for (u64 b = 1; b < n; b++) {
        int ok = 1;
        for (int i = 0; i < ns && ok; i++)
            if (!stab[i][mpow(b, (n - 1) / sQ[i])]) ok = 0;
        sacc += (u64)ok;
    }
    printf("%llu %llu %llu %llu %llu %llu %llu\n", (unsigned long long)jp, (unsigned long long)jz,
           (unsigned long long)jm, (unsigned long long)Htot, (unsigned long long)Hminus, (unsigned long long)acc,
           (unsigned long long)sacc);
    return 0;
}
