/* brute.c - exact acceptance statistics of the strong test and of the anchored
 * tests Phi_{2^k}, by brute force over EVERY unit of Z/N.
 *
 * usage: brute LO HI        (all odd composite N with LO <= N < HI, HI <= 2^31)
 *
 * Write N-1 = 2^s d, d odd.  For every unit a mod N the program computes the
 * Jacobi symbol (a/N) and the residues a^(2^j d) mod N, j = 0..s-1, and tallies
 *
 *   phi = number of units
 *   L   = number of strong liars  (a^d = 1, or a^(2^j d) = -1 for some 0 <= j < s)
 *   M   = number of units with Jacobi symbol -1
 *   F   = number of units with Jacobi -1 and a^((N-1)/2) = -1
 *   Fp  = number of units with Jacobi +1 and a^((N-1)/2) = -1
 *
 * and, when F > 0, for each level k = min(s,KCAP)..2 (anchored test with
 * z(a) = a^((N-1)/2^k)), over the units with Jacobi symbol -1:
 *
 *   nanch      = number of distinct anchors z1 (values z(a) of first-round passers)
 *   W          = sum over distinct anchors of cnt(z1) = #{a : J(a) = -1, z(a) = z1}
 *   cmin, cmax = min / max over anchors of
 *                c(z1) = #{a : J(a) = -1, z(a) in {z1^i : i odd}}
 *   S2, S3, S4 = sum over anchors of cnt(z1) * c(z1)^(m-1), m = 2, 3, 4
 *
 * so the exact acceptance probability of the m-round anchored test at level k
 * with bases uniform on {J = -1} is S_m / M^m.  (Phi4 = level 2, m = 4;
 * Phi8 = level 3, m = 3.)
 *
 * No counting formula is used.  The only shortcut is complete multiplicativity
 * in a: a^d = p^d * (a/p)^d mod N and (a/N) = (p/N) * ((a/p)/N) for the smallest
 * prime factor p of a; p^d is computed by square-and-multiply for every prime p.
 *
 * Output: one line per odd composite N:
 *   N s phi L M F Fp [ | k nanch W cmin cmax S2 S3 S4 ]...
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;
#define KCAP 10

static void pr128(u128 x) {
    char buf[48]; int i = 47; buf[i] = 0;
    if (!x) buf[--i] = '0';
    while (x) { buf[--i] = (char)('0' + (int)(x % 10)); x /= 10; }
    fputs(buf + i, stdout);
}

/* Jacobi symbol (a/n), n odd positive: binary algorithm with quadratic reciprocity */
static int jacobi(u64 a, u64 n) {
    int t = 1;
    a %= n;
    while (a) {
        while ((a & 1) == 0) { a >>= 1; u64 r = n & 7; if (r == 3 || r == 5) t = -t; }
        u64 tmp = a; a = n; n = tmp;
        if ((a & 3) == 3 && (n & 3) == 3) t = -t;
        a %= n;
    }
    return n == 1 ? t : 0;
}

static u32 powmod(u32 b, u32 e, u32 n) {
    u64 r = 1, x = b % n;
    while (e) { if (e & 1) r = r * x % n; x = x * x % n; e >>= 1; }
    return (u32)r;
}

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: brute LO HI\n"); return 2; }
    u32 LO = (u32)strtoul(argv[1], 0, 10), HI = (u32)strtoul(argv[2], 0, 10);
    u32 *spf = calloc(HI, 4);
    for (u32 i = 2; i < HI; i++)
        if (!spf[i]) for (u64 j = i; j < HI; j += i) if (!spf[j]) spf[j] = i;
    u32 *v0 = malloc(4 * (size_t)HI), *cur = malloc(4 * (size_t)HI);
    u32 *cnt = malloc(4 * (size_t)HI), *stamp = calloc(HI, 4);
    signed char *jac = malloc(HI);
    unsigned char *pass = malloc(HI);
    u32 stampv = 0;

    for (u32 N = LO | 1; N < HI; N += 2) {
        if (N < 9 || spf[N] == N) continue;            /* odd composites only */
        int s = __builtin_ctz(N - 1);
        u32 d = (N - 1) >> s;

        jac[1] = 1; v0[1] = 1;
        for (u32 a = 2; a < N; a++) {
            u32 p = spf[a];
            if (p == a) {
                jac[a] = (signed char)jacobi(a, N);
                v0[a] = jac[a] ? powmod(a, d, N) : 0;
            } else {
                u32 q = a / p;
                jac[a] = (signed char)(jac[p] * jac[q]);
                v0[a] = jac[a] ? (u32)((u64)v0[p] * v0[q] % N) : 0;
            }
        }

        u64 phi = 0, L = 0, M = 0, F = 0, Fp = 0;
        for (u32 a = 1; a < N; a++) {
            pass[a] = 0;
            if (!jac[a]) continue;
            phi++;
            if (jac[a] < 0) M++;
            u32 x = v0[a];
            int liar = (x == 1), ps = 0;
            for (int j = 0; j < s; j++) {
                if (x == N - 1) { liar = 1; ps = (j == s - 1); break; }
                if (j < s - 1) x = (u32)((u64)x * x % N);
            }
            pass[a] = (unsigned char)ps;
            L += (u64)liar;
            if (ps) { if (jac[a] < 0) F++; else Fp++; }
        }
        printf("%u %d %llu %llu %llu %llu %llu", N, s,
               (unsigned long long)phi, (unsigned long long)L, (unsigned long long)M,
               (unsigned long long)F, (unsigned long long)Fp);

        if (F > 0 && s >= 2) {
            memcpy(cur, v0, 4 * (size_t)N);            /* cur[a] = a^((N-1)/2^k), k = s */
            for (int k = s; k >= 2; k--) {
                if (k <= KCAP) {
                    memset(cnt, 0, 4 * (size_t)N);
                    for (u32 a = 1; a < N; a++) if (jac[a] < 0) cnt[cur[a]]++;
                    stampv++;
                    u64 nanch = 0, W = 0, cmin = ~0ull, cmax = 0;
                    u128 S2 = 0, S3 = 0, S4 = 0;
                    for (u32 a = 1; a < N; a++) {
                        if (jac[a] >= 0 || !pass[a]) continue;
                        u32 z = cur[a];
                        if (stamp[z] == stampv) continue;
                        stamp[z] = stampv;
                        u64 c = 0;
                        u32 w = z, z2 = (u32)((u64)z * z % N);
                        for (u32 i = 0; i < (1u << (k - 1)); i++) { c += cnt[w]; w = (u32)((u64)w * z2 % N); }
                        u64 wt = cnt[z];
                        nanch++; W += wt;
                        if (c < cmin) cmin = c;
                        if (c > cmax) cmax = c;
                        S2 += (u128)wt * c; S3 += (u128)wt * c * c; S4 += (u128)wt * c * c * c;
                    }
                    printf(" | %d %llu %llu %llu %llu ", k, (unsigned long long)nanch,
                           (unsigned long long)W, (unsigned long long)cmin, (unsigned long long)cmax);
                    pr128(S2); putchar(' '); pr128(S3); putchar(' '); pr128(S4);
                }
                if (k > 2)
                    for (u32 a = 1; a < N; a++) if (jac[a]) cur[a] = (u32)((u64)cur[a] * cur[a] % N);
            }
        }
        putchar('\n');
    }
    return 0;
}
