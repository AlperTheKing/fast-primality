/*
 * c3enum.c -- referee's enumeration of ALL Carmichael numbers N = p q r with three
 * prime factors p < q < r and plo <= p <= phi (no bound on q, r, N).
 *
 * Method (own derivation).  Korselt: q-1 | pr-1, r-1 | pq-1, p-1 | qr-1.
 * Put h3 = (pq-1)/(r-1) and h2 = (pr-1)/(q-1).  Because r-1 >= q, 2 <= h3 <= p-1
 * (h3 = 1 would give r = pq).  Eliminating r:
 *        (q-1) * Delta = (p-1)(p+h3),      Delta = h2*h3 - p^2 > 0,
 * and q > p is equivalent to Delta < p + h3.  So for every h3 in [2, p-1] and every
 * h2 with 0 < h2*h3 - p^2 < p + h3 such that Delta divides (p-1)(p+h3):
 *        q = 1 + (p-1)(p+h3)/Delta,  r = 1 + (pq-1)/h3   (must be an integer),
 * and the triple is kept if q, r are prime, r > q and all three Korselt
 * divisibilities hold (re-checked in 128-bit arithmetic).  Every triple has exactly
 * one (h3, h2), so nothing is listed twice.
 *
 * Primality of q, r (< 2^63): trial division by the first twelve primes and the
 * strong test to these twelve bases (proof for n < 3.18e23, Sorenson-Webster 2017).
 *
 * Output: one line "p q r" per Carmichael number.
 * usage: c3enum plo phi
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static inline u64 mont_mul(u64 a, u64 b, u64 n, u64 nneg) {
    u128 t = (u128)a * b;
    u64 tlo = (u64)t, thi = (u64)(t >> 64);
    u64 m = tlo * nneg;
    u64 mnhi = (u64)(((u128)m * n) >> 64);
    u128 r = (u128)thi + mnhi + (tlo != 0);
    if (r >= n) r -= n;
    return (u64)r;
}
static int is_prime_u64(u64 n) {
    static const u64 sp[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) { if (n % sp[i] == 0) return n == sp[i]; }
    u64 inv = n;
    for (int i = 0; i < 6; i++) inv *= 2 - n * inv;
    u64 nneg = (u64)0 - inv;
    u64 one = ((u64)0 - n) % n;
    u64 r2 = (u64)(((u128)one * one) % n);
    u64 mone = n - one;
    u64 d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 b = mont_mul(sp[i], r2, n, nneg), x = one;
        for (u64 e = d; e; e >>= 1) { if (e & 1) x = mont_mul(x, b, n, nneg); b = mont_mul(b, b, n, nneg); }
        if (x == one || x == mone) continue;
        int ok = 0;
        for (int j = 1; j < s; j++) { x = mont_mul(x, x, n, nneg); if (x == mone) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: c3enum plo phi\n"); return 1; }
    u64 plo = strtoull(argv[1], 0, 10), phi = strtoull(argv[2], 0, 10);
    if (phi >= (1ULL << 21)) { fprintf(stderr, "phi too large for 64-bit intermediates\n"); return 1; }
    if (plo < 3) plo = 3;
    for (u64 p = plo | 1; p <= phi; p += 2) {
        if (!is_prime_u64(p)) continue;
        u64 p2 = p * p;
        for (u64 h3 = 2; h3 < p; h3++) {
            u64 A = (p - 1) * (p + h3);
            for (u64 h2 = p2 / h3 + 1;; h2++) {
                u64 D = h2 * h3 - p2;
                if (D >= p + h3) break;
                if (A % D) continue;
                u64 q = 1 + A / D;
                u64 pq1 = p * q - 1;
                if (pq1 % h3) continue;
                u64 r = 1 + pq1 / h3;
                if (r <= q) continue;
                if (!is_prime_u64(q) || !is_prime_u64(r)) continue;
                u128 pr1 = (u128)p * r - 1, qr1 = (u128)q * r - 1;
                if (pr1 % (q - 1) || qr1 % (p - 1) || pq1 % (r - 1)) continue;
                printf("%llu %llu %llu\n", (unsigned long long)p, (unsigned long long)q, (unsigned long long)r);
            }
        }
    }
    return 0;
}
