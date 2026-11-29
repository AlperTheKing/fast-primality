// torus_lifted.c
// Brute-force test of the torus half of PROOF-v2.md Section 5 and of Lemma 3' (first part):
//   R = (Z/n)[X]/(X^2 - c), (c/n) = -1,  T = {u : u*conj(u) = 1},  H = {z unit : z^n = conj(z)}.
// For every odd composite non-square n in [LO,HI) and one c for every sign pattern
// ((c/p_1),...,(c/p_w)) that occurs among c = -1, 2, 3, ... (bounded by CMAX):
//   * H is enumerated: H_i by brute force over all of R/p_i^e_i, H as the CRT product.
//     (z^n = conj(z) mod n  <=>  mod every p_i^e_i; only this elementary reduction is used.)
//   * torus side, odd q with q^v || n+1, j in 1..v: every g in T with g^(q^j) = 1 and
//     gcd(x0 - 1, n) = 1, g^(q^(j-1)) = x0 + x1 X  (Definition), deduplicated by <g>;
//     Lemma 1' (torus): order q^j in every T_i (mod p_i^e_i and mod p_i), q^j | p_i - chi_i,
//     S_i' = {u in T_i : u^(q^v) = 1} cyclic of order q^(b_i'), j <= b_i' <= v, b_i' = min(v, v_q(p_i-chi_i));
//     count of z in H whose y' = (conj(z)/z)^((n+1)/q^v) passes the lifted condition,
//     compared with |H| * A / |S'| and with |H| * q^(j(1-w)).
//   * scalar side, odd q with q^v || n-1: the same for y = N(z)^((n-1)/q^v) and the anchors in (Z/n)^*.
//   * pairs of anchors at two different odd primes (any sides): the fractions multiply.
// usage: torus_lifted LO HI [-all] [-pmax P] [-cmax C] [-v] [-only n]
//   default: only the (n, c) that can have an anchor at an odd q with q^2 | n+1 or q^2 | n-1
//            (q | p_i - chi_i resp. q | p_i - 1 for all i);  -all: every (n, c)
//   -pmax P: skip n with a prime power factor above P (default 1200)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t u8;
typedef unsigned __int128 u128;
typedef struct { u32 a, b; } el;       // a + b X

static u64 powmod(u64 a, u64 e, u64 n) { u64 r = 1 % n; a %= n; while (e) { if (e & 1) r = r * a % n; a = a * a % n; e >>= 1; } return r; }
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 ipow(u64 a, int e) { u64 r = 1; while (e-- > 0) r *= a; return r; }
static int vq(u64 m, u64 q) { int k = 0; while (m && m % q == 0) { m /= q; k++; } return k; }
static u64 invmod(u64 a, u64 n) {       // a^-1 mod n, 0 if not a unit
    int64_t t = 0, nt = 1, r = (int64_t)n, nr = (int64_t)(a % n);
    while (nr) { int64_t qq = r / nr, x = t - qq * nt; t = nt; nt = x; x = r - qq * nr; r = nr; nr = x; }
    if (r != 1) return 0;
    return (u64)(t < 0 ? t + (int64_t)n : t);
}
static inline el rmul(el x, el y, u64 m, u64 c) {
    u64 a = ((u64)x.a * y.a + ((u64)x.b * y.b % m) * c) % m;
    u64 b = ((u64)x.a * y.b + (u64)x.b * y.a) % m;
    return (el){ (u32)a, (u32)b };
}
static el rpow(el x, u64 e, u64 m, u64 c) {
    el r = { (u32)(1 % m), 0 };
    while (e) { if (e & 1) r = rmul(r, x, m, c); x = rmul(x, x, m, c); e >>= 1; }
    return r;
}
static inline u64 rnorm(el x, u64 m, u64 c) { return ((u64)x.a * x.a + m - ((u64)x.b * x.b % m) * c % m) % m; }
static inline el rconj(el x, u64 m) { return (el){ x.a, (u32)(x.b ? m - x.b : 0) }; }
static inline int risone(el x) { return x.a == 1 && x.b == 0; }
static inline u64 key(el x, u64 n) { return (u64)x.a * n + x.b; }

#define MAXF 8
typedef struct { int k; u64 p[MAXF]; int e[MAXF]; } fac_t;
static void factor(u64 n, fac_t *f) {
    f->k = 0;
    for (u64 d = 2; d * d <= n; d += (d == 2) ? 1 : 2)
        if (n % d == 0) { int e = 0; while (n % d == 0) { n /= d; e++; } if (f->k < MAXF) { f->p[f->k] = d; f->e[f->k++] = e; } }
    if (n > 1 && f->k < MAXF) { f->p[f->k] = n; f->e[f->k++] = 1; }
}
static int is_square(u64 n) { u64 r = 0; while ((r + 1) * (r + 1) <= n) r++; return r * r == n; }
static int jacobi(int64_t a, u64 n) {
    a %= (int64_t)n; if (a < 0) a += (int64_t)n;
    u64 x = (u64)a; int t = 1;
    while (x) {
        while (!(x & 1)) { x >>= 1; u64 r = n & 7; if (r == 3 || r == 5) t = -t; }
        u64 tmp = x; x = n; n = tmp;
        if ((x & 3) == 3 && (n & 3) == 3) t = -t;
        x %= n;
    }
    return n == 1 ? t : 0;
}

// ---------------------------------------------------------------- counters
static u64 st_n, st_nc, st_Hsum, st_cases_t, st_cases_t_partial, st_cases_s, st_cases_s_partial, st_mis, st_viol, st_eq, st_X,
           st_pairs, st_pair_mis, st_l1, st_t_uneq, st_t_bmj[16], st_s_bmj[16], st_Hformula_bad, st_tt_pairs, st_ts_pairs, st_ss_pairs,
           st_t_nofull, st_anch_t, st_anch_s, st_neg_cases, st_neg_mis, st_skipped;
static int opt_all = 0, opt_v = 0;
#define X(...) do { st_X++; printf("X "); printf(__VA_ARGS__); printf("\n"); } while (0)

typedef struct { u64 k; u8 f; } ent;
static int cmp_ent(const void *a, const void *b) { u64 x = ((const ent *)a)->k, y = ((const ent *)b)->k; return x < y ? -1 : x > y; }
static int cmp_u64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }
static int find_ent(const ent *t, u64 nt, u64 k) {
    u64 lo = 0, hi = nt;
    while (lo < hi) { u64 mid = (lo + hi) / 2; if (t[mid].k < k) lo = mid + 1; else hi = mid; }
    return (lo < nt && t[lo].k == k) ? (int)t[lo].f : 0;
}
static long find_u64(const u64 *t, u64 nt, u64 k) {
    u64 lo = 0, hi = nt;
    while (lo < hi) { u64 mid = (lo + hi) / 2; if (t[mid] < k) lo = mid + 1; else hi = mid; }
    return (lo < nt && t[lo] == k) ? (long)lo : -1;
}

// a stored case, for the pair test
typedef struct { int side; u64 q; int j; u64 rep; u64 *bits; u64 num, den; int partial; } case_t;
static case_t cases[4096]; static int ncases;

static void do_nc(u64 n, const fac_t *fn, int64_t cint) {
    int w = fn->k, Om = 0;
    u64 mods[MAXF], c = (u64)((cint % (int64_t)n + (int64_t)n) % (int64_t)n);
    int chi[MAXF];
    for (int i = 0; i < w; i++) {
        Om += fn->e[i]; mods[i] = ipow(fn->p[i], fn->e[i]);
        u64 l = powmod(c % fn->p[i], (fn->p[i] - 1) / 2, fn->p[i]);
        chi[i] = (l == 1) ? 1 : -1;
    }
    // ---- local kernels H_i and norm-one groups T_i by brute force
    el *Hi[MAXF], *Ti[MAXF]; u64 nH[MAXF], nT[MAXF];
    u64 Hsize = 1;
    for (int i = 0; i < w; i++) {
        u64 m = mods[i], p = fn->p[i], ci = c % m;
        u8 *inL = malloc(m);
        for (u64 x = 0; x < m; x++) inL[x] = (x % p != 0) && powmod(x, n - 1, m) == 1;
        u64 capH = 64, capT = 64; Hi[i] = malloc(capH * sizeof(el)); Ti[i] = malloc(capT * sizeof(el)); nH[i] = nT[i] = 0;
        for (u64 x0 = 0; x0 < m; x0++)
            for (u64 x1 = 0; x1 < m; x1++) {
                el z = { (u32)x0, (u32)x1 };
                u64 nz = rnorm(z, m, ci);
                if (nz % p == 0) continue;                 // not a unit
                if (nz == 1) { if (nT[i] == capT) { capT *= 2; Ti[i] = realloc(Ti[i], capT * sizeof(el)); } Ti[i][nT[i]++] = z; }
                if (!inL[nz]) continue;                    // z^n = conj(z) implies N(z)^(n-1) = 1
                el zn = rpow(z, n, m, ci), zc = rconj(z, m);
                if (zn.a == zc.a && zn.b == zc.b) { if (nH[i] == capH) { capH *= 2; Hi[i] = realloc(Hi[i], capH * sizeof(el)); } Hi[i][nH[i]++] = z; }
            }
        free(inL);
        Hsize *= nH[i];
        // the local counts quoted in PROOF.md (Lemma 4): gcd(n-p, p^2-1) inert, gcd(n^2-1, p-1) split
        u64 hf = chi[i] < 0 ? gcd64((n - p) % (p * p - 1), p * p - 1) : gcd64(((u128)n * n - 1) % (p - 1), p - 1);
        if (hf != nH[i]) { st_Hformula_bad++; X("n=%llu c=%lld p=%llu: |H_i| brute %llu != quoted formula %llu", (unsigned long long)n, (long long)cint, (unsigned long long)p, (unsigned long long)nH[i], (unsigned long long)hf); }
        u64 tf = ipow(p, fn->e[i] - 1) * (p - (u64)chi[i]);
        if (tf != nT[i]) X("n=%llu c=%lld p=%llu: |T_i| brute %llu != p^(e-1)(p-chi) = %llu", (unsigned long long)n, (long long)cint, (unsigned long long)p, (unsigned long long)nT[i], (unsigned long long)tf);
    }
    if (Hsize > 20000000ULL) { st_skipped++; for (int i = 0; i < w; i++) { free(Hi[i]); free(Ti[i]); } return; }
    st_nc++; st_Hsum += Hsize;
    // ---- CRT idempotents
    u64 E[MAXF];
    for (int i = 0; i < w; i++) { u64 co = n / mods[i]; E[i] = co * invmod(co % mods[i], mods[i]) % n; }
    // ---- H as a list
    el *H = malloc((Hsize ? Hsize : 1) * sizeof(el));
    u8 *neg = malloc(Hsize ? Hsize : 1);
    {
        u64 idx[MAXF] = {0};
        for (u64 h = 0; h < Hsize; h++) {
            u64 a = 0, b = 0;
            for (int i = 0; i < w; i++) { a = (a + E[i] * Hi[i][idx[i]].a) % n; b = (b + E[i] * Hi[i][idx[i]].b) % n; }
            H[h] = (el){ (u32)a, (u32)b };
            el zn = rpow(H[h], n, n, c), zc = rconj(H[h], n);
            if (zn.a != zc.a || zn.b != zc.b) X("n=%llu c=%lld: CRT element is not in H", (unsigned long long)n, (long long)cint);
            neg[h] = jacobi((int64_t)rnorm(H[h], n, c), n) == -1;
            for (int i = 0; i < w; i++) { if (++idx[i] < nH[i]) break; idx[i] = 0; }
        }
    }
    u64 words = (Hsize + 63) / 64;
    ncases = 0;
    fac_t fm, fp; factor(n - 1, &fm); factor(n + 1, &fp);
    u64 *ky = malloc((Hsize ? Hsize : 1) * sizeof(u64)); int8_t *lev = malloc(Hsize ? Hsize : 1);
    for (int side = 0; side < 2; side++) {             // 0: scalar (n-1), 1: torus (n+1)
        const fac_t *ff = side ? &fp : &fm;
        for (int a = 0; a < ff->k; a++) {
            u64 q = ff->p[a]; int v = ff->e[a];
            if (q == 2) continue;
            u64 qv = ipow(q, v);
            // ---- local Sylow groups S_i (scalar) / S_i' (torus) by brute force
            int bi[MAXF]; el *Si[MAXF]; u64 nS[MAXF];
            int anypossible = 1;
            for (int i = 0; i < w; i++) {
                u64 m = mods[i], ci = c % m, cnt = 0, cnt1 = 0;
                Si[i] = NULL; nS[i] = 0;
                if (side == 0) {
                    Si[i] = malloc(qv * sizeof(el) + 16);
                    for (u64 x = 1; x < m; x++) if (powmod(x, qv, m) == 1) { if (cnt < qv) Si[i][cnt] = (el){ (u32)x, 0 }; cnt++; if (powmod(x, q, m) == 1) cnt1++; }
                } else {
                    Si[i] = malloc(qv * sizeof(el) + 16);
                    for (u64 t = 0; t < nT[i]; t++) { el u = rpow(Ti[i][t], qv, m, ci); if (risone(u)) { if (cnt < qv) Si[i][cnt] = Ti[i][t]; cnt++; if (risone(rpow(Ti[i][t], q, m, ci))) cnt1++; } }
                }
                nS[i] = cnt;
                int k = vq(cnt, q);
                if (ipow(q, k) != cnt || cnt > qv) X("n=%llu c=%lld side=%d q=%llu p=%llu: local Sylow count %llu not a power of q <= q^v", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, (unsigned long long)fn->p[i], (unsigned long long)cnt);
                bi[i] = k;
                int kf = vq(side ? fn->p[i] - (u64)chi[i] : fn->p[i] - 1, q); if (kf > v) kf = v;
                if (k != kf) X("n=%llu c=%lld side=%d q=%llu p=%llu: b_i brute %d != min(v, v_q(p - chi)) = %d", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, (unsigned long long)fn->p[i], k, kf);
                if (k >= 1 && cnt1 != q) X("n=%llu c=%lld side=%d q=%llu p=%llu: local Sylow group not cyclic", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, (unsigned long long)fn->p[i]);
                if (k == 0) anypossible = 0;
            }
            // ---- projections of every z in H:  y = N(z)^((n-1)/q^v)  or  y' = (conj(z)/z)^((n+1)/q^v);  chain y^(q^k)
            el *P = malloc((size_t)(v + 1) * (Hsize ? Hsize : 1) * sizeof(el));
            u8 *okv = malloc(Hsize ? Hsize : 1);
            for (u64 h = 0; h < Hsize; h++) {
                el y;
                if (side == 0) { y = (el){ (u32)powmod(rnorm(H[h], n, c), (n - 1) / qv, n), 0 }; }
                else {
                    u64 inv = invmod(rnorm(H[h], n, c), n);
                    el zc = rconj(H[h], n), u = rmul(zc, zc, n, c);          // conj(z)/z = conj(z)^2 / N(z)
                    u = (el){ (u32)((u64)u.a * inv % n), (u32)((u64)u.b * inv % n) };
                    if (rnorm(u, n, c) != 1) X("n=%llu c=%lld: conj(z)/z not of norm one", (unsigned long long)n, (long long)cint);
                    y = rpow(u, (n + 1) / qv, n, c);
                }
                P[h] = y;
                for (int k = 1; k <= v; k++) { y = rpow(y, q, n, c); P[(size_t)k * Hsize + h] = y; }
                okv[h] = risone(y);
                if (!okv[h]) X("n=%llu c=%lld side=%d q=%llu: an element of H has y^(q^v) != 1", (unsigned long long)n, (long long)cint, side, (unsigned long long)q);
            }
            for (int j = 1; j <= v; j++) {
                u64 qj = ipow(q, j), qj1 = qj / q, phi = qj - qj1;
                // ---- anchors: every g in the CRT product of the local q^v-torsion (this contains every g with g^(q^j) = 1)
                u64 prodS = 1; for (int i = 0; i < w; i++) prodS *= nS[i];
                u64 *ak = malloc((prodS ? prodS : 1) * sizeof(u64)); el *ae = malloc((prodS ? prodS : 1) * sizeof(el)); u64 na = 0;
                {
                    u64 idx[MAXF] = {0};
                    for (u64 t = 0; t < prodS; t++) {
                        u64 ga = 0, gb = 0;
                        for (int i = 0; i < w; i++) { ga = (ga + E[i] * Si[i][idx[i]].a) % n; gb = (gb + E[i] * Si[i][idx[i]].b) % n; }
                        el g = { (u32)ga, (u32)gb };
                        el gp = rpow(g, qj1, n, c);
                        // Definition: g^(q^j) = 1 and gcd(first coordinate of g^(q^(j-1)) minus 1, n) = 1 (g in T resp. G)
                        int inset = side ? (rnorm(g, n, c) == 1) : (g.b == 0 && gcd64(g.a, n) == 1);
                        if (inset && risone(rpow(gp, q, n, c)) && gcd64((gp.a + n - 1) % n, n) == 1) { ak[na] = key(g, n); ae[na++] = g; }
                        for (int i = 0; i < w; i++) { if (++idx[i] < nS[i]) break; idx[i] = 0; }
                    }
                }
                // sort anchors by key (keep elements aligned)
                ent *order = malloc((na ? na : 1) * sizeof(ent));
                u64 *aks = malloc((na ? na : 1) * sizeof(u64));
                for (u64 t = 0; t < na; t++) aks[t] = ak[t];
                qsort(aks, na, sizeof(u64), cmp_u64);
                u8 *avis = calloc(na ? na : 1, 1);
                int alldiv = 1;
                for (int i = 0; i < w; i++) if ((side ? fn->p[i] - (u64)chi[i] : fn->p[i] - 1) % qj) alldiv = 0;
                u64 exp_anch = 0, exp_sub = 0;
                if (alldiv) { exp_anch = 1; exp_sub = 1; for (int i = 0; i < w; i++) exp_anch *= phi; for (int i = 0; i < w - 1; i++) exp_sub *= phi; }
                u64 nsub = 0;
                int bmin = bi[0], bsum = 0, uneq = 0, fullex = 1;
                for (int i = 0; i < w; i++) { if (bi[i] < bmin) bmin = bi[i]; bsum += bi[i]; if (bi[i] != bi[0]) uneq = 1; if (bi[i] != v) fullex = 0; }
                // lifted condition, first half, for every z in H
                for (u64 h = 0; h < Hsize; h++) {
                    if (!okv[h]) { lev[h] = -1; continue; }
                    int l = 0;
                    while (!risone(P[(size_t)(j + l) * Hsize + h])) l++;
                    lev[h] = (int8_t)l; ky[h] = key(P[(size_t)l * Hsize + h], n);
                }
                for (u64 t = 0; t < na; t++) {
                    long pos = find_u64(aks, na, ak[t]);
                    if (avis[pos]) continue;
                    el g = ae[t];
                    // powers of g
                    ent *G = malloc(qj * sizeof(ent));
                    el x = { 1, 0 }; u64 rep = ~0ULL; int okgrp = 1;
                    for (u64 k = 0; k < qj; k++) {
                        if (k > 0 && risone(x)) okgrp = 0;
                        G[k].k = key(x, n); G[k].f = (k % q != 0) ? 2 : 1;
                        if (k % q != 0) {
                            long ps = find_u64(aks, na, G[k].k);
                            if (ps < 0) X("n=%llu c=%lld side=%d q=%llu j=%d: a generator of <g> is not an anchor", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j);
                            else avis[ps] = 1;
                            if (G[k].k < rep) rep = G[k].k;
                        }
                        x = rmul(x, g, n, c);
                    }
                    if (!okgrp || !risone(x)) X("n=%llu c=%lld side=%d q=%llu j=%d: <g> does not have q^j elements", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j);
                    qsort(G, qj, sizeof(ent), cmp_ent);
                    nsub++;
                    // ---- Lemma 1'
                    for (int i = 0; i < w; i++) {
                        u64 m = mods[i], p = fn->p[i];
                        el gm = { (u32)(g.a % m), (u32)(g.b % m) }, gp = { (u32)(g.a % p), (u32)(g.b % p) }, y;
                        u64 om = 0, op = 0;
                        y = (el){ 1, 0 }; do { y = rmul(y, gm, m, c % m); om++; } while (!risone(y) && om <= qj);
                        y = (el){ 1, 0 }; do { y = rmul(y, gp, p, c % p); op++; } while (!risone(y) && op <= qj);
                        u64 tors = 0;
                        for (u64 s = 0; s < nS[i]; s++) if (risone(rpow(Si[i][s], qj, m, c % m))) tors++;
                        st_l1++;
                        if (om != qj || op != qj) X("lemma1' n=%llu c=%lld side=%d q=%llu j=%d p=%llu: orders %llu (mod p^e), %llu (mod p) != q^j", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j, (unsigned long long)p, (unsigned long long)om, (unsigned long long)op);
                        if ((side ? p - (u64)chi[i] : p - 1) % qj) X("lemma1' n=%llu c=%lld side=%d q=%llu j=%d p=%llu: q^j does not divide p - chi", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j, (unsigned long long)p);
                        if (!(j <= bi[i] && bi[i] <= v)) X("lemma1' n=%llu c=%lld side=%d q=%llu j=%d p=%llu: b_i = %d outside [j,v]", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j, (unsigned long long)p, bi[i]);
                        if (tors != qj) X("lemma1' n=%llu c=%lld side=%d q=%llu j=%d p=%llu: image of <g> is not the subgroup of order q^j of S_i", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j, (unsigned long long)p);
                    }
                    // ---- count over H
                    u64 *bits = calloc(words ? words : 1, sizeof(u64));
                    u64 cnt = 0, cntneg = 0, negH = 0;
                    for (u64 h = 0; h < Hsize; h++) {
                        if (neg[h]) negH++;
                        int l = lev[h];
                        if (l < 0) continue;
                        int m = find_ent(G, qj, ky[h]);
                        if (m && (l == 0 || m == 2)) { cnt++; bits[h >> 6] |= (u64)1 << (h & 63); if (neg[h]) cntneg++; }
                    }
                    u128 A = qj, pw = 1;
                    for (int l = 1; l <= bmin - j; l++) { for (int i = 0; i < w; i++) pw *= q; A += (u128)phi * pw; }
                    u128 Sz = 1; for (int i = 0; i < bsum; i++) Sz *= q;
                    u128 qjw1 = 1; for (int i = 0; i < w - 1; i++) qjw1 *= qj;
                    if ((u128)Hsize * A % Sz) X("n=%llu c=%lld side=%d q=%llu j=%d: |H|*A/|S| not an integer", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j);
                    u64 pred = (u64)((u128)Hsize * A / Sz);
                    if (side) { st_cases_t++; if (j < v) st_cases_t_partial++; if (uneq) st_t_uneq++; st_t_bmj[bmin - j]++; if (!fullex) st_t_nofull++; }
                    else { st_cases_s++; if (j < v) st_cases_s_partial++; st_s_bmj[bmin - j]++; }
                    if (cnt != pred) { st_mis++; X("count n=%llu c=%lld side=%d q=%llu v=%d j=%d rep=%llu: brute %llu != |H|*A/|S| = %llu (|H|=%llu)", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, v, j, (unsigned long long)rep, (unsigned long long)cnt, (unsigned long long)pred, (unsigned long long)Hsize); }
                    if ((u128)cnt * qjw1 > (u128)Hsize) { st_viol++; X("bound n=%llu c=%lld side=%d q=%llu j=%d: %llu > |H| q^(j(1-w))", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j, (unsigned long long)cnt); }
                    if ((u128)cnt * qjw1 == (u128)Hsize) st_eq++;
                    // among the z in H with (N(z)/n) = -1 (the set the ring round samples from) the fraction is the same
                    // when both halves are non-empty; recorded, compared with negH * A / |S|
                    if (negH) { st_neg_cases++; if ((u128)negH * A % Sz || (u128)cntneg * Sz != (u128)negH * A) st_neg_mis++; }
                    if (opt_v) printf("%c %llu %lld %llu %d %d %llu %llu %llu %llu %d\n", side ? 'U' : 'V', (unsigned long long)n, (long long)cint, (unsigned long long)q, v, j, (unsigned long long)rep, (unsigned long long)cnt, (unsigned long long)pred, (unsigned long long)Hsize, bmin);
                    if (ncases < 4096) cases[ncases++] = (case_t){ side, q, j, rep, bits, (u64)A, (u64)Sz, j < v };
                    else free(bits);
                    free(G);
                }
                if (side) st_anch_t += na; else st_anch_s += na;
                if (nsub != exp_sub || na != exp_anch) X("enum n=%llu c=%lld side=%d q=%llu j=%d: %llu anchors in %llu subgroups, expected %llu in %llu", (unsigned long long)n, (long long)cint, side, (unsigned long long)q, j, (unsigned long long)na, (unsigned long long)nsub, (unsigned long long)exp_anch, (unsigned long long)exp_sub);
                free(ak); free(ae); free(order); free(aks); free(avis);
                (void)anypossible;
            }
            free(P); free(okv);
            for (int i = 0; i < w; i++) free(Si[i]);
        }
    }
    // ---- pairs at two different odd primes
    for (int a = 0; a < ncases; a++)
        for (int b = a + 1; b < ncases; b++) {
            case_t *x = &cases[a], *y = &cases[b];
            if (x->q == y->q) continue;
            u64 cnt = 0;
            for (u64 wd = 0; wd < words; wd++) cnt += (u64)__builtin_popcountll(x->bits[wd] & y->bits[wd]);
            u128 num = (u128)Hsize * x->num * y->num, den = (u128)x->den * y->den;
            st_pairs++;
            if (x->side && y->side) st_tt_pairs++; else if (x->side || y->side) st_ts_pairs++; else st_ss_pairs++;
            if (num % den || (u128)cnt != num / den) { st_pair_mis++; X("pair n=%llu c=%lld (%d,%llu,%d) (%d,%llu,%d): brute %llu, predicted %llu%s", (unsigned long long)n, (long long)cint, x->side, (unsigned long long)x->q, x->j, y->side, (unsigned long long)y->q, y->j, (unsigned long long)cnt, (unsigned long long)(num / den), num % den ? " (not an integer)" : ""); }
        }
    for (int a = 0; a < ncases; a++) free(cases[a].bits);
    free(H); free(neg); free(ky); free(lev);
    for (int i = 0; i < w; i++) { free(Hi[i]); free(Ti[i]); }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s LO HI [-all] [-pmax P] [-cmax C] [-v] [-only n]\n", argv[0]); return 2; }
    u64 LO = strtoull(argv[1], 0, 10), HI = strtoull(argv[2], 0, 10), pmax = 1200, only = 0; int64_t cmax = 200;
    for (int i = 3; i < argc; i++) {
        if (!strcmp(argv[i], "-all")) opt_all = 1;
        else if (!strcmp(argv[i], "-v")) opt_v = 1;
        else if (!strcmp(argv[i], "-pmax") && i + 1 < argc) pmax = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-cmax") && i + 1 < argc) cmax = strtoll(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-only") && i + 1 < argc) only = strtoull(argv[++i], 0, 10);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if (only) { LO = only; HI = only + 1; }
    for (u64 n = LO | 1; n < HI; n += 2) {
        if (n < 9) continue;
        fac_t fn; factor(n, &fn);
        if (fn.k == 1 && fn.e[0] == 1) continue;
        if (is_square(n)) continue;
        int skip = 0;
        for (int i = 0; i < fn.k; i++) if (ipow(fn.p[i], fn.e[i]) > pmax) skip = 1;
        if (skip) continue;
        fac_t fm, fp; factor(n - 1, &fm); factor(n + 1, &fp);
        // one c for every sign pattern
        int seen[1 << MAXF]; memset(seen, 0, sizeof(seen));
        int used = 0;
        for (int64_t cc = -1; cc <= cmax && cc < (int64_t)n; cc++) {
            if (cc == 0 || cc == 1) continue;
            if (jacobi(cc, n) != -1) continue;
            int pat = 0;
            for (int i = 0; i < fn.k; i++) {
                u64 p = fn.p[i]; u64 l = powmod((u64)((cc % (int64_t)p + (int64_t)p) % (int64_t)p), (p - 1) / 2, p);
                if (l == 1) pat |= 1 << i;
            }
            if (seen[pat]) continue;
            seen[pat] = 1;
            // can an anchor at an odd q with q^2 | n+1 (or n-1) exist for this pattern?
            int interesting = 0;
            for (int a = 0; a < fp.k; a++) {
                if (fp.p[a] == 2 || fp.e[a] < 2) continue;
                int ok = 1;
                for (int i = 0; i < fn.k; i++) if ((fn.p[i] - ((pat >> i & 1) ? 1 : (u64)-1)) % fp.p[a]) ok = 0;
                if (ok) interesting = 1;
            }
            for (int a = 0; a < fm.k; a++) {
                if (fm.p[a] == 2 || fm.e[a] < 2) continue;
                int ok = 1;
                for (int i = 0; i < fn.k; i++) if ((fn.p[i] - 1) % fm.p[a]) ok = 0;
                if (ok) interesting = 1;
            }
            if (!opt_all && !interesting) continue;
            if (!used) { used = 1; st_n++; }
            do_nc(n, &fn, cc);
        }
    }
    printf("# moduli n with at least one (n,c) processed: %llu;  (n,c) pairs: %llu;  sum of |H|: %llu\n", (unsigned long long)st_n, (unsigned long long)st_nc, (unsigned long long)st_Hsum);
    printf("# torus (n,c,q,j,subgroup) cases: %llu (partial j<v: %llu; unequal b_i': %llu; no full torus anchor possible: %llu); torus anchors found: %llu\n", (unsigned long long)st_cases_t, (unsigned long long)st_cases_t_partial, (unsigned long long)st_t_uneq, (unsigned long long)st_t_nofull, (unsigned long long)st_anch_t);
    printf("# torus cases by b-j:"); for (int i = 0; i < 16; i++) if (st_t_bmj[i]) printf(" %d:%llu", i, (unsigned long long)st_t_bmj[i]); printf("\n");
    printf("# scalar-in-ring (n,c,q,j,subgroup) cases: %llu (partial: %llu); scalar anchors found: %llu\n", (unsigned long long)st_cases_s, (unsigned long long)st_cases_s_partial, (unsigned long long)st_anch_s);
    printf("# scalar cases by b-j:"); for (int i = 0; i < 16; i++) if (st_s_bmj[i]) printf(" %d:%llu", i, (unsigned long long)st_s_bmj[i]); printf("\n");
    printf("# count != |H|*A/|S|: %llu;  count > |H| q^(j(1-w)): %llu;  equality with |H| q^(j(1-w)): %llu\n", (unsigned long long)st_mis, (unsigned long long)st_viol, (unsigned long long)st_eq);
    printf("# cases where H has elements of norm symbol -1: %llu; of these the count among them differs from (their number)*A/|S|: %llu\n", (unsigned long long)st_neg_cases, (unsigned long long)st_neg_mis);
    printf("# pairs: %llu (torus-torus %llu, torus-scalar %llu, scalar-scalar %llu), mismatches %llu\n", (unsigned long long)st_pairs, (unsigned long long)st_tt_pairs, (unsigned long long)st_ts_pairs, (unsigned long long)st_ss_pairs, (unsigned long long)st_pair_mis);
    printf("# (n,c) skipped because |H| > 2e7: %llu\n", (unsigned long long)st_skipped);
    printf("# Lemma 1' local checks: %llu;  |H_i| formula mismatches: %llu;  X lines: %llu\n", (unsigned long long)st_l1, (unsigned long long)st_Hformula_bad, (unsigned long long)st_X);
    return st_X ? 1 : 0;
}
