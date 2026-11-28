/*
 * localbf.c -- referee's local enumeration modulo one prime power q = p^e.
 *
 * Visits every unit a of Z/q exactly once and tallies, for the global exponent
 * data (d odd, s) of some N = 1 (mod q-part) with N-1 = 2^s d:
 *     x = a^d,  y_i = x^(2^i) (0 <= i < s),  eps = (a/p)^e  (the factor of the Jacobi symbol),
 * mode 0 ("direct"):    a = 1, 2, ..., q-1 (multiples of p skipped); x by square-and-multiply
 *                       for each a; (a/p) by Euler's criterion for each a.
 * mode 1 ("generator"): a runs through g^0, g^1, ..., g^(n-1) for a generator g of (Z/q)^*
 *                       (n = p^(e-1)(p-1)); x is updated by one multiplication with g^d
 *                       ((ab)^d = a^d b^d), and (a/p) = (-1)^j for a = g^j.  The program
 *                       checks that g^j != 1 for 0 < j < n and g^n = 1 (so each unit is
 *                       visited exactly once), that (g/p) = -1 by Euler's criterion, and
 *                       re-computes x and (a/p) directly for every 2^20-th element.
 * The Chinese remainder theorem (the only theory used) then gives the global counts;
 * that combination is done in calc.py.
 *
 * Output (text):
 *   q p e n mode
 *   units <n>  eps+ <count>  eps- <count>
 *   x1 <#a: a^d = 1>
 *   m <j> <#a: a^(2^j d) = -1>          for j = 0..s-1
 *   half- <#a: y_{s-1} = -1, eps = +1> <same with eps = -1>
 *   lev <k> <z> <eps> <count>           for every a with y_{s-1} = -1: z = y_{s-k}, 2 <= k <= min(s, KCAP)
 *
 * usage: localbf p e d s mode      (q < 2^62; d decimal, < 2^127)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;
#define KCAP 12
#define TSZ 8192

static u64 q, p, n;
static inline u64 mm(u64 a, u64 b, u64 m) {
    if (m <= 0xFFFFFFFFULL) return (a * b) % m;     /* a, b < m < 2^32: no overflow */
    return (u64)(((u128)a * b) % m);
}
static u64 pm(u64 a, u128 e, u64 m) {
    u64 r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mm(r, a, m); a = mm(a, a, m); e >>= 1; }
    return r;
}

/* tiny open-addressing table: key (k, z, eps) -> count */
static struct ent { int k; u64 z; int eps; u64 c; int used; } tab[TSZ];
static void add(int k, u64 z, int eps) {
    u64 h = (z * 0x9E3779B97F4A7C15ULL + (u64)k * 1315423911ULL + (u64)(eps + 1)) % TSZ;
    for (int probes = 0; probes < TSZ; probes++) {
        struct ent *t = &tab[h];
        if (!t->used) { t->used = 1; t->k = k; t->z = z; t->eps = eps; t->c = 1; return; }
        if (t->k == k && t->z == z && t->eps == eps) { t->c++; return; }
        h = (h + 1) % TSZ;
    }
    fprintf(stderr, "table full\n"); exit(2);
}

static u64 units, epsp, epsm, x1, mj[128], halfp, halfm;
static int s, e_;

static void visit(u64 x, int eps) {
    u64 y[130];
    units++;
    if (eps > 0) epsp++; else epsm++;
    if (x == 1) x1++;
    y[0] = x;
    if (x == q - 1) mj[0]++;
    for (int i = 1; i < s; i++) {
        y[i] = mm(y[i - 1], y[i - 1], q);
        if (y[i] == q - 1) mj[i]++;
    }
    if (y[s - 1] == q - 1) {
        if (eps > 0) halfp++; else halfm++;
        for (int k = 2; k <= s && k <= KCAP; k++) add(k, y[s - k], eps);
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: localbf p e d s mode\n"); return 1; }
    p = strtoull(argv[1], 0, 10); e_ = atoi(argv[2]);
    u128 d = 0; for (const char *c = argv[3]; *c; c++) d = d * 10 + (u128)(*c - '0');
    s = atoi(argv[4]); int mode = atoi(argv[5]);
    if (s < 1 || s > 127) { fprintf(stderr, "bad s\n"); return 1; }
    q = 1; for (int i = 0; i < e_; i++) q *= p;
    n = q / p * (p - 1);
    printf("%llu %llu %d %llu %d\n", (unsigned long long)q, (unsigned long long)p, e_, (unsigned long long)n, mode);
    if (mode == 0) {
        for (u64 a = 1; a < q; a++) {
            if (a % p == 0) continue;
            u64 leg = pm(a % p, (p - 1) / 2, p);
            if (leg != 1 && leg != p - 1) { fprintf(stderr, "Euler criterion failed: p not prime?\n"); return 3; }
            int eps = (leg == 1 || (e_ % 2 == 0)) ? 1 : -1;
            visit(pm(a, d, q), eps);
        }
    } else {
        /* factor n by trial division, find a generator */
        u64 fac[64]; int nf = 0; u64 r = n;
        for (u64 f = 2; f * f <= r; f++) if (r % f == 0) { fac[nf++] = f; while (r % f == 0) r /= f; }
        if (r > 1) fac[nf++] = r;
        u64 g = 2;
        for (;; g++) {
            if (g % p == 0) continue;
            int ok = 1;
            for (int i = 0; i < nf && ok; i++) if (pm(g, n / fac[i], q) == 1) ok = 0;
            if (ok) break;
        }
        if (pm(g % p, (p - 1) / 2, p) != p - 1) { fprintf(stderr, "generator is a residue?\n"); return 3; }
        u64 gd = pm(g, d, q), a = 1, x = 1;
        for (u64 j = 0; j < n; j++) {
            if (j > 0 && a == 1) { fprintf(stderr, "g is not a generator\n"); return 3; }
            int eps = ((j & 1) && (e_ & 1)) ? -1 : 1;
            if ((j & 0xFFFFF) == 0) {   /* spot re-computation from scratch */
                u64 leg = pm(a % p, (p - 1) / 2, p);
                int eps2 = (leg == 1 || (e_ % 2 == 0)) ? 1 : -1;
                if (pm(a, d, q) != x || eps2 != eps) { fprintf(stderr, "spot check failed\n"); return 3; }
            }
            visit(x, eps);
            a = mm(a, g, q); x = mm(x, gd, q);
        }
        if (a != 1) { fprintf(stderr, "g^n != 1\n"); return 3; }
        printf("generator %llu\n", (unsigned long long)g);
    }
    printf("units %llu eps+ %llu eps- %llu\n", (unsigned long long)units, (unsigned long long)epsp, (unsigned long long)epsm);
    printf("x1 %llu\n", (unsigned long long)x1);
    for (int j = 0; j < s; j++) printf("m %d %llu\n", j, (unsigned long long)mj[j]);
    printf("half- %llu %llu\n", (unsigned long long)halfp, (unsigned long long)halfm);
    for (int i = 0; i < TSZ; i++) if (tab[i].used)
        printf("lev %d %llu %d %llu\n", tab[i].k, (unsigned long long)tab[i].z, tab[i].eps, (unsigned long long)tab[i].c);
    return 0;
}
