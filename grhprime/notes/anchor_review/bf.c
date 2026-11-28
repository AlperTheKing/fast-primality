/*
 * bf.c -- referee's exhaustive enumeration for the counting audit.
 *
 * For every odd N in [lo, hi) (optionally only composites) the program visits
 * EVERY residue a in 1..N-1, and tallies what the three procedures of SPEC.md
 * section 2.4 do with base a.  Nothing is taken from the factorisation of N and
 * no counting formula is used.  The only shortcut: a -> a^d mod N and
 * a -> (a/N) are completely multiplicative in a, so for composite a they are
 * obtained from the values at a's least prime factor and its cofactor (one
 * multiplication); for prime a they are computed directly (square-and-multiply,
 * binary Jacobi algorithm).  naive_ref.py does the same job with no shortcut at
 * all and is compared with this program line by line.
 *
 * Notation: N-1 = 2^s d, d odd.  x = a^d, y_i = x^(2^i).
 *
 * Output, one line per N:
 *   N s phi M L nE1 nE1p emis nlev  then per level k = 2..min(s,KCAP):
 *   k norb smin smax nval bad lit sum2 sum3 sum4
 * where
 *   phi   number of units (a with Jacobi symbol != 0)
 *   M     number of units with Jacobi symbol -1  (the "retained" bases)
 *   L     number of units passing the strong test of S7
 *   nE1   number of a with (a/N) = -1 and a^((N-1)/2) = -1 (first anchored round passes)
 *   nE1p  number of a with (a/N) = +1 and a^((N-1)/2) = -1
 *   emis  number of strong liars with a^((N-1)/2) != (a/N)
 *   level k (needs 2^k | N-1): z(a) = a^((N-1)/2^k); c(z) = #{a retained: z(a) = z},
 *   tallied over the a counted in nE1 (the only ones a later round can accept,
 *   because every accepted z has z^(2^(k-1)) = -1).  The accepted set for anchor
 *   z1 is O(z1) = {z1^i : i odd}  ( = {z1,-z1} for k = 2, {z1,-z1,z1^3,-z1^3} for k = 3).
 *   norb  number of distinct sets O(z1) met;  S(O) = sum of c over O
 *   smin, smax  extreme values of S(O);  nval number of distinct z with c(z) > 0
 *   bad   number of orbits whose walk did not close after exactly 2^(k-1) steps
 *   lit   k = 2: sum_z c(z) (c(z)+c(-z))^3 ; k = 3: sum_z c(z) (c(z)+c(-z)+c(z^3)+c(-z^3))^2 ;
 *         computed literally from the wording of SPEC 2.4, without orbits; 0 for k > 3
 *   sum2, sum3, sum4   sum over orbits of S(O)^2, S(O)^3, S(O)^4
 * With bases uniform on the retained units the m-round anchored test at level k
 * accepts with probability  (sum over orbits S(O)^m) / M^m ; Phi4 = lit(k=2)/M^4,
 * Phi8 = lit(k=3)/M^3 ; S7 accepts with probability (L/phi)^7.
 *
 * usage: bf lo hi offset stride [include_primes]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint32_t u32;
typedef uint64_t u64;
typedef unsigned __int128 u128;

#define KCAP 24

static u32 *lpf, *cof;
static u32 *pw, *Xs, *cnt, *lst, *vlist, *zbuf;
static int8_t *jc;
static uint8_t *vis;

static inline u32 mulmod(u32 a, u32 b, u32 n) { return (u32)(((u64)a * b) % n); }

static u32 powmod(u32 a, u32 e, u32 n) {
    u32 r = 1 % n;
    a %= n;
    while (e) {
        if (e & 1) r = mulmod(r, a, n);
        a = mulmod(a, a, n);
        e >>= 1;
    }
    return r;
}

/* Jacobi symbol (a/n), n odd positive: binary algorithm with reciprocity */
static int jacobi(u32 a, u32 n) {
    int t = 1;
    a %= n;
    while (a) {
        while ((a & 1) == 0) {
            a >>= 1;
            u32 r = n & 7;
            if (r == 3 || r == 5) t = -t;
        }
        u32 tmp = a; a = n; n = tmp;
        if ((a & 3) == 3 && (n & 3) == 3) t = -t;
        a %= n;
    }
    return n == 1 ? t : 0;
}

static void pr128(u128 v) {
    char buf[48]; int i = 47; buf[i] = 0;
    if (v == 0) { fputs(" 0", stdout); return; }
    while (v) { buf[--i] = (char)('0' + (int)(v % 10)); v /= 10; }
    putchar(' '); fputs(buf + i, stdout);
}

static void doN(u32 N) {
    u32 nm1 = N - 1;
    int s = __builtin_ctz(nm1);
    u32 d = nm1 >> s;
    pw[1] = 1; jc[1] = 1;
    for (u32 a = 2; a < N; a++) {
        u32 b = cof[a];
        if (b == 1) { pw[a] = powmod(a, d, N); jc[a] = (int8_t)jacobi(a, N); }
        else { u32 p = lpf[a]; pw[a] = mulmod(pw[p], pw[b], N); jc[a] = (int8_t)(jc[p] * jc[b]); }
    }
    u64 phi = 0, M = 0, L = 0, nE1 = 0, nE1p = 0, emis = 0;
    u32 nX = 0;
    for (u32 a = 1; a < N; a++) {
        int j = jc[a];
        if (!j) continue;
        phi++;
        if (j < 0) M++;
        u32 x = pw[a], y = x;
        int liar = (x == 1 || x == nm1);
        for (int i = 1; i < s; i++) {
            if (y == 1) break;
            y = mulmod(y, y, N);
            if (y == nm1) liar = 1;
        }
        /* y = a^((N-1)/2) (if the loop stopped early, y = 1 and stays 1) */
        if (liar) {
            L++;
            if ((j > 0 && y != 1) || (j < 0 && y != nm1)) emis++;
        }
        if (y == nm1) {
            if (j < 0) { nE1++; Xs[nX++] = x; }
            else nE1p++;
        }
    }
    int nlev = (s >= 2) ? ((s < KCAP ? s : KCAP) - 1) : 0;
    printf("%u %d %llu %llu %llu %llu %llu %llu %d", N, s, (unsigned long long)phi,
           (unsigned long long)M, (unsigned long long)L, (unsigned long long)nE1,
           (unsigned long long)nE1p, (unsigned long long)emis, nlev);
    for (int k = 2; k <= s && k <= KCAP; k++) {
        u32 nt = 0, nv = 0;
        for (u32 i = 0; i < nX; i++) {
            u32 z = Xs[i];
            for (int q = 0; q < s - k; q++) z = mulmod(z, z, N);
            zbuf[i] = z;
            if (cnt[z]++ == 0) lst[nt++] = z;
        }
        u128 lit = 0;
        if (k == 2) {
            for (u32 i = 0; i < nt; i++) {
                u32 z = lst[i];
                u64 S = (u64)cnt[z] + cnt[N - z];
                lit += (u128)cnt[z] * S * S * S;
            }
        } else if (k == 3) {
            for (u32 i = 0; i < nt; i++) {
                u32 z = lst[i];
                u32 z3 = mulmod(mulmod(z, z, N), z, N);
                u64 S = (u64)cnt[z] + cnt[N - z] + cnt[z3] + cnt[N - z3];
                lit += (u128)cnt[z] * S * S;
            }
        }
        u64 norb = 0, smin = ~0ULL, smax = 0, bad = 0;
        u128 s2 = 0, s3 = 0, s4 = 0;
        u64 olen = 1ULL << (k - 1);
        for (u32 i = 0; i < nt; i++) {
            u32 z = lst[i];
            if (vis[z]) continue;
            u32 z2 = mulmod(z, z, N), w = z;
            u64 S = 0, steps = 0;
            do {
                S += cnt[w];
                if (!vis[w]) { vis[w] = 1; vlist[nv++] = w; }
                w = mulmod(w, z2, N);
                steps++;
            } while (w != z && steps <= olen + 1);
            if (steps != olen) bad++;
            norb++;
            if (S < smin) smin = S;
            if (S > smax) smax = S;
            s2 += (u128)S * S;
            s3 += (u128)S * S * S;
            s4 += (u128)S * S * S * S;
        }
        if (norb == 0) smin = 0;
        printf(" %d %llu %llu %llu %u %llu", k, (unsigned long long)norb,
               (unsigned long long)smin, (unsigned long long)smax, nt, (unsigned long long)bad);
        pr128(lit); pr128(s2); pr128(s3); pr128(s4);
        for (u32 i = 0; i < nt; i++) cnt[lst[i]] = 0;
        for (u32 i = 0; i < nv; i++) vis[vlist[i]] = 0;
    }
    putchar('\n');
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: bf lo hi offset stride [include_primes]\n"); return 1; }
    u32 lo = (u32)strtoul(argv[1], 0, 10), hi = (u32)strtoul(argv[2], 0, 10);
    u32 off = (u32)strtoul(argv[3], 0, 10), stride = (u32)strtoul(argv[4], 0, 10);
    int incp = argc > 5 ? atoi(argv[5]) : 0;
    if (hi > (1u << 31)) { fprintf(stderr, "hi too large\n"); return 1; }
    lpf = calloc((size_t)hi + 1, 4); cof = calloc((size_t)hi + 1, 4);
    pw = malloc(((size_t)hi + 1) * 4); Xs = malloc(((size_t)hi + 1) * 4);
    cnt = calloc((size_t)hi + 1, 4); lst = malloc(((size_t)hi + 1) * 4);
    vlist = malloc(((size_t)hi + 1) * 4); zbuf = malloc(((size_t)hi + 1) * 4);
    jc = malloc((size_t)hi + 1); vis = calloc((size_t)hi + 1, 1);
    for (u32 i = 2; i <= hi; i++) {
        if (!lpf[i]) for (u64 j = i; j <= hi; j += i) if (!lpf[j]) lpf[j] = i;
        cof[i] = i / lpf[i];
    }
    if (lo < 3) lo = 3;
    if (!(lo & 1)) lo++;
    for (u32 N = lo; N < hi; N += 2) {
        if (((N - 3) / 2) % stride != off) continue;
        if (!incp && lpf[N] == N) continue;
        doN(N);
    }
    return 0;
}
