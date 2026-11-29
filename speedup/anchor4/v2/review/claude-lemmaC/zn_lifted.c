// zn_lifted.c
// Brute-force test of PROOF-v2.md Section 5 (anchors of partial order) in (Z/n)^*.
// Fast twin of zn_lifted.py; same line formats, so the two outputs can be diffed.
// Written from the statements of the note (Definition, Lemma 1', lifted condition,
// Lemma C, Lemma 2'); nothing is taken from a4v2.c or ref/.
//
// usage: zn_lifted LO HI PHI [options]
//   composites: every odd composite non-square n in [LO,HI)
//   primes:     every odd prime n in [LO,PHI)
//   -q          no per-case lines (only X lines and the summary)
//   -nofilter   anchor search over every g in [1,n-1] (default: g is first restricted to the
//               residues x mod p^e (largest prime power of n) with x^(q^j) = 1, found by brute force)
//   -pv2        primes: only the odd q with q^2 | n-1
//   -part K M   only the n with (n>>1) % M == K   (to split a range over processes)
//   -only n     only this n
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t u8;
typedef unsigned __int128 u128;

static inline u64 mulmod(u64 a, u64 b, u64 n) { return a * b % n; }   // n < 2^32
static u64 powmod(u64 a, u64 e, u64 n) {
    u64 r = 1 % n; a %= n;
    while (e) { if (e & 1) r = mulmod(r, a, n); a = mulmod(a, a, n); e >>= 1; }
    return r;
}
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 ipow(u64 a, int e) { u64 r = 1; while (e-- > 0) r *= a; return r; }
static u128 upow_sat(u128 a, int e) {
    u128 r = 1; const u128 cap = (u128)1 << 100;
    while (e-- > 0) { r *= a; if (r > cap) return cap; }
    return r;
}
static int vq(u64 m, u64 q) { int k = 0; while (m % q == 0) { m /= q; k++; } return k; }

#define MAXF 16
typedef struct { int k; u64 p[MAXF]; int e[MAXF]; } fac_t;
static void factor(u64 n, fac_t *f) {
    f->k = 0;
    for (u64 d = 2; d * d <= n; d += (d == 2) ? 1 : 2)
        if (n % d == 0) { int e = 0; while (n % d == 0) { n /= d; e++; } f->p[f->k] = d; f->e[f->k++] = e; }
    if (n > 1) { f->p[f->k] = n; f->e[f->k++] = 1; }
}
static int is_square(u64 n) { u64 r = 0; while ((r + 1) * (r + 1) <= n) r++; return r * r == n; }

// ---------------------------------------------------------------- counters
enum { C_cases, C_cases_partial, C_cases_full, C_cases_unequal_b, C_cases_nonsquarefree, C_cases_eq_lemmaC, C_cases_eq_lemma2,
       C_count_mismatch, C_viol_lemmaC, C_viol_lemma2, C_lvl_cases, C_lvl_mismatch, C_two_cases, C_two_cases_anchor2_exists,
       C_viol_two, C_two_mismatch, C_pair_cases, C_pair_cases_lifted_lifted, C_pair_mismatch, C_viol_pair, C_composites,
       C_composites_with_anchor, C_triples_nqj, C_triples_with_anchor, C_primes, C_prime_cases, C_prime_cases_partial,
       C_prime_bases_tested, C_prime_rejections, C_X_lines, C_bases_tested, C_pair_cases_partial_involved,
       C_cases_partial_unequal_b, C_cases_partial_fullexists, C_cases_partial_nofull, C_cases_omega_ge3_partial, C_NUM };
static const char *cname[C_NUM] = { "cases", "cases_partial", "cases_full", "cases_unequal_b", "cases_nonsquarefree", "cases_eq_lemmaC",
       "cases_eq_lemma2", "count_mismatch", "viol_lemmaC", "viol_lemma2", "lvl_cases", "lvl_mismatch", "two_cases",
       "two_cases_anchor2_exists", "viol_two", "two_mismatch", "pair_cases", "pair_cases_lifted_lifted", "pair_mismatch", "viol_pair",
       "composites", "composites_with_anchor", "triples_nqj", "triples_with_anchor", "primes", "prime_cases", "prime_cases_partial",
       "prime_bases_tested", "prime_rejections", "X_lines", "bases_tested", "pair_cases_partial_involved", "cases_partial_unequal_b",
       "cases_partial_fullexists", "cases_partial_nofull", "cases_omega_ge3_partial" };
static u64 C[C_NUM], cnt_bmj[40], cnt_omega[MAXF + 1];
static double tight2 = 0, tight2w = 0;       // max of count*q^(j(Omega-1))/(n-1), and with the anchor at 2
static u64 tight2_n, tight2_q, tight2w_n, tight2w_q; static int tight2_j, tight2w_j;

static int opt_lines = 1, opt_filter = 1, opt_pv2 = 0;
static int maxv = 0, maxj = 0;

#define X(...) do { C[C_X_lines]++; printf("X "); printf(__VA_ARGS__); printf("\n"); } while (0)

// ---------------------------------------------------------------- work arrays
static u64 CAP;
static u32 *Pw[40];       // Pw[k][b] = y^(q^k)
static u32 *halfp, *tt, *anch, *elv;
static int8_t *lev;
static u8 *mem, *vis, *okv, *sgn;

typedef struct { u64 q; int j; u64 rep; int mode; u64 *bits; u64 num, den; int partial; } case_t;
static case_t *cases; static int ncases, capcases;
static void add_case(u64 q, int j, u64 rep, int mode, u64 *bits, u64 num, u64 den, int partial) {
    if (ncases == capcases) { capcases = capcases ? 2 * capcases : 64; cases = realloc(cases, capcases * sizeof(case_t)); }
    cases[ncases++] = (case_t){ q, j, rep, mode, bits, num, den, partial };
}

static int cmp_u32(const void *a, const void *b) { u32 x = *(const u32 *)a, y = *(const u32 *)b; return x < y ? -1 : x > y; }

static int is_anchor(u64 g, u64 n, u64 q, u64 qj1) {
    // Definition: g^(q^j) = 1 and gcd(g^(q^(j-1)) - 1, n) = 1
    u64 gp = powmod(g, qj1, n);
    if (powmod(gp, q, n) != 1) return 0;
    return gcd64((gp + n - 1) % n, n) == 1;
}

// all anchors of order q^j in [1,n-1], ascending
static u64 find_anchors(u64 n, const fac_t *fn, const u64 *mods, u64 q, u64 qj, u64 qj1) {
    u64 na = 0;
    int big = 0;
    for (int i = 1; i < fn->k; i++) if (mods[i] > mods[big]) big = i;
    if (!opt_filter || fn->k == 1) {
        for (u64 g = 1; g < n; g++) if (is_anchor(g, n, q, qj1)) anch[na++] = (u32)g;
    } else {
        u64 m = mods[big];
        for (u64 x = 1; x < m; x++) {
            if (powmod(x, qj, m) != 1) continue;         // necessary: g^(q^j) = 1 mod n implies it mod m
            for (u64 g = x; g < n; g += m) if (is_anchor(g, n, q, qj1)) anch[na++] = (u32)g;
        }
        qsort(anch, na, sizeof(u32), cmp_u32);
    }
    return na;
}

// write the powers of g (order qj) to elv[0..qj-1]; returns 1 if they are qj distinct elements and g^qj = 1
static int gen_powers(u64 g, u64 n, u64 qj) {
    u64 x = 1; int ok = 1;
    for (u64 k = 0; k < qj; k++) { if (k > 0 && x == 1) ok = 0; elv[k] = (u32)x; x = mulmod(x, g, n); }
    return ok && x == 1;
}

static void fill_powers(u64 n, u64 q, int v, u64 exp0) {
    for (int k = 0; k <= v; k++) if (!Pw[k]) Pw[k] = malloc(CAP * sizeof(u32));
    for (u64 b = 1; b < n; b++) {
        u64 y = powmod(b, exp0, n);
        Pw[0][b] = (u32)y;
        for (int k = 1; k <= v; k++) { y = powmod(y, q, n); Pw[k][b] = (u32)y; }
        okv[b] = (y == 1);      // y^(q^v) = 1 ?  ("An element with y^(q^v) != 1 is rejected.")
    }
}

// lifted condition, first half, for all b:  lev = -1 (rejected), else l >= 0 least with y^(q^(j+l)) = 1, tt = y^(q^l)
static void fill_lev(u64 n, int j) {
    for (u64 b = 1; b < n; b++) {
        if (!okv[b]) { lev[b] = -1; continue; }
        int l = 0;
        while (Pw[j + l][b] != 1) l++;
        lev[b] = (int8_t)l; tt[b] = Pw[l][b];
    }
}

static void do_prime(u64 n) {
    fac_t fm; factor(n - 1, &fm);
    for (int a = 0; a < fm.k; a++) {
        u64 q = fm.p[a]; int v = fm.e[a];
        if (q == 2) continue;
        if (opt_pv2 && v < 2) continue;
        u64 qv = ipow(q, v);
        fill_powers(n, q, v, (n - 1) / qv);
        for (int j = 1; j <= v; j++) {
            u64 qj = ipow(q, j), qj1 = qj / q;
            u64 na = 0;
            for (u64 g = 1; g < n; g++) if (is_anchor(g, n, q, qj1)) anch[na++] = (u32)g;
            fill_lev(n, j);
            int nsub = 0;
            for (u64 ai = 0; ai < na; ai++) {
                u64 g = anch[ai];
                if (vis[g]) continue;
                gen_powers(g, n, qj);
                u64 rep = n;
                for (u64 k = 0; k < qj; k++) {
                    int gen = (k % q != 0);            // g^k generates <g> iff q does not divide k
                    mem[elv[k]] = gen ? 2 : 1;
                    if (gen) { vis[elv[k]] = 1; if (elv[k] < rep) rep = elv[k]; }
                }
                nsub++;
                u64 cnt = 0;
                for (u64 b = 1; b < n; b++) {
                    int l = lev[b];
                    if (l < 0) continue;
                    int m = mem[tt[b]];
                    if (m && (l == 0 || m == 2)) cnt++;
                }
                if (opt_lines) printf("R %llu %llu %d %d %llu %llu\n", (unsigned long long)n, (unsigned long long)q, v, j, (unsigned long long)rep, (unsigned long long)cnt);
                C[C_prime_cases]++; if (j < v) C[C_prime_cases_partial]++;
                C[C_prime_bases_tested] += n - 1;
                if (cnt != n - 1) { C[C_prime_rejections]++; X("prime n=%llu q=%llu v=%d j=%d g=%llu: only %llu of %llu bases pass", (unsigned long long)n, (unsigned long long)q, v, j, (unsigned long long)rep, (unsigned long long)cnt, (unsigned long long)(n - 1)); }
                for (u64 k = 0; k < qj; k++) mem[elv[k]] = 0;
            }
            for (u64 ai = 0; ai < na; ai++) vis[anch[ai]] = 0;
            if (nsub != 1) X("prime n=%llu q=%llu j=%d: %d anchor subgroups (expected 1)", (unsigned long long)n, (unsigned long long)q, j, nsub);
        }
    }
}

static void do_composite(u64 n, const fac_t *fn) {
    int omega = fn->k, Omega = 0;
    u64 mods[MAXF], nm1 = n - 1;
    for (int i = 0; i < omega; i++) { Omega += fn->e[i]; mods[i] = ipow(fn->p[i], fn->e[i]); }
    C[C_composites]++;
    fac_t fm; factor(nm1, &fm);
    int haveL = 0, ex2 = 0, s = 0; u64 L = 0, f2n = 1, f2d = 1;
    u64 words = (n + 63) / 64;
    ncases = 0;
    for (int a = 0; a < fm.k; a++) {
        u64 q = fm.p[a]; int v = fm.e[a];
        if (q == 2) continue;
        u64 qv = ipow(q, v);
        int havey = 0, bi[MAXF];
        for (int j = 1; j <= v; j++) {
            u64 qj = ipow(q, j), qj1 = qj / q, phi = qj - qj1;
            C[C_triples_nqj]++;
            u64 na = find_anchors(n, fn, mods, q, qj, qj1);
            // ---- deduplicate by the subgroup generated; remember one generator per subgroup
            u64 nsub = 0;
            u32 *subg = NULL; u64 capsub = 0;
            for (u64 ai = 0; ai < na; ai++) {
                u64 g = anch[ai];
                if (vis[g]) continue;
                if (!gen_powers(g, n, qj)) X("n=%llu q=%llu j=%d g=%llu: <g> does not have q^j elements", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)g);
                for (u64 k = 0; k < qj; k++) {
                    if (k % q == 0) continue;
                    vis[elv[k]] = 1;
                    if (!is_anchor(elv[k], n, q, qj1)) X("n=%llu q=%llu j=%d: generator %u of <%llu> is not an anchor", (unsigned long long)n, (unsigned long long)q, j, elv[k], (unsigned long long)g);
                }
                if (nsub == capsub) { capsub = capsub ? 2 * capsub : 16; subg = realloc(subg, capsub * sizeof(u32)); }
                subg[nsub++] = (u32)g;
            }
            for (u64 ai = 0; ai < na; ai++) vis[anch[ai]] = 0;
            if (opt_lines) printf("N %llu %llu %d %d %llu %llu\n", (unsigned long long)n, (unsigned long long)q, v, j, (unsigned long long)na, (unsigned long long)nsub);
            int alldiv = 1;
            for (int i = 0; i < omega; i++) if ((fn->p[i] - 1) % qj) alldiv = 0;
            u128 exp_sub = alldiv ? upow_sat(phi, omega - 1) : 0, exp_anch = alldiv ? upow_sat(phi, omega) : 0;
            if ((u128)nsub != exp_sub || (u128)na != exp_anch)
                X("enum n=%llu q=%llu j=%d: %llu anchors in %llu subgroups, expected %llu in %llu", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)na, (unsigned long long)nsub, (unsigned long long)exp_anch, (unsigned long long)exp_sub);
            if (!nsub) { free(subg); continue; }
            C[C_triples_with_anchor]++;
            // ---- per-n data by brute force, on first use
            if (!haveL) {
                haveL = 1;
                u64 L2 = 0;
                for (u64 b = 1; b < n; b++) {
                    u64 h = powmod(b, nm1 / 2, n);
                    halfp[b] = (u32)h;
                    if (mulmod(h, h, n) == 1) L++;
                    if (h == n - 1) ex2 = 1;
                    sgn[b] = (h == 1 || h == n - 1);
                    if (powmod(b, nm1, n) == 1) L2++;
                }
                u64 Lf = 1;
                for (int i = 0; i < omega; i++) Lf *= gcd64(nm1, fn->p[i] - 1);
                if (Lf != L) X("n=%llu: |L| brute %llu != prod gcd(n-1,p_i-1) = %llu", (unsigned long long)n, (unsigned long long)L, (unsigned long long)Lf);
                if (L2 != L) X("n=%llu: |L| two ways differ", (unsigned long long)n);
                if (opt_lines) printf("L %llu %d %d %llu\n", (unsigned long long)n, omega, Omega, (unsigned long long)L);
                C[C_composites_with_anchor]++;
                s = vq(nm1, 2);
                int k = 0;
                for (int i = 0; i < omega; i++) {
                    u64 c2 = 0, e2 = (u64)1 << s;
                    for (u64 x = 1; x < mods[i]; x++) if (powmod(x, e2, mods[i]) == 1) c2++;
                    int ci = vq(c2, 2);
                    if (((u64)1 << ci) != c2) X("n=%llu: 2-Sylow count not a power of 2", (unsigned long long)n);
                    if (ci == s) k++;
                }
                if ((k == omega) != ex2) X("n=%llu: existence of b with b^((n-1)/2)=-1 (%d) disagrees with 2^s | p_i-1 for all i", (unsigned long long)n, ex2);
                if (k == omega) { f2n = 2; f2d = (u64)1 << omega; } else { f2n = 1; f2d = (u64)1 << k; }
            }
            if (!havey) {
                havey = 1;
                fill_powers(n, q, v, nm1 / qv);
                for (int i = 0; i < omega; i++) {
                    u64 c = 0;
                    for (u64 x = 1; x < mods[i]; x++) if (powmod(x, qv, mods[i]) == 1) c++;
                    int k = vq(c, q);
                    if (ipow(q, k) != c) X("n=%llu q=%llu p=%llu: #{x: x^(q^v)=1} = %llu is not a power of q", (unsigned long long)n, (unsigned long long)q, (unsigned long long)fn->p[i], (unsigned long long)c);
                    bi[i] = k;
                    int kf = vq(fn->p[i] - 1, q); if (kf > v) kf = v;
                    if (k != kf) X("n=%llu q=%llu p=%llu: b_i brute %d != min(v, v_q(p-1))", (unsigned long long)n, (unsigned long long)q, (unsigned long long)fn->p[i], k);
                    if (k >= 1) {
                        u64 c1 = 0;
                        for (u64 x = 1; x < mods[i]; x++) if (powmod(x, q, mods[i]) == 1) c1++;
                        if (c1 != q) X("n=%llu q=%llu p=%llu: S_i not cyclic (%llu elements of order dividing q)", (unsigned long long)n, (unsigned long long)q, (unsigned long long)fn->p[i], (unsigned long long)c1);
                    }
                }
                if (opt_lines) {
                    printf("S %llu %llu %d ", (unsigned long long)n, (unsigned long long)q, v);
                    for (int i = 0; i < omega; i++) printf("%s%d", i ? "," : "", bi[i]);
                    printf("\n");
                }
            }
            fill_lev(n, j);
            u64 tors[MAXF];
            for (int i = 0; i < omega; i++) {
                tors[i] = 0;
                for (u64 x = 1; x < mods[i]; x++) if (powmod(x, qj, mods[i]) == 1) tors[i]++;
            }
            int bmin = bi[0], bsum = 0, uneq = 0, fullex = 1;
            for (int i = 0; i < omega; i++) { if (bi[i] < bmin) bmin = bi[i]; bsum += bi[i]; if (bi[i] != bi[0]) uneq = 1; if (bi[i] != v) fullex = 0; }
            // A = q^j + phi(q^j) * sum_{l=1}^{b-j} q^(omega*l),  |S| = q^(sum b_i)
            u128 A = qj, pw = 1;
            for (int l = 1; l <= bmin - j; l++) { pw *= upow_sat(q, omega); A += (u128)phi * pw; }
            u128 Sz = upow_sat(q, bsum);
            u128 qjw1 = upow_sat(qj, omega - 1), qjO1 = upow_sat(qj, Omega - 1);
            for (u64 si = 0; si < nsub; si++) {
                u64 g = subg[si];
                gen_powers(g, n, qj);
                u64 rep = n;
                for (u64 k = 0; k < qj; k++) {
                    int gen = (k % q != 0);
                    mem[elv[k]] = gen ? 2 : 1;
                    if (gen && elv[k] < rep) rep = elv[k];
                }
                // ---- Lemma 1'
                for (int i = 0; i < omega; i++) {
                    u64 p = fn->p[i], op = 0, om = 0, x;
                    x = 1; do { x = x * (rep % p) % p; op++; } while (x != 1 && op <= qj);
                    x = 1; do { x = x * (rep % mods[i]) % mods[i]; om++; } while (x != 1 && om <= qj);
                    if (op != qj || om != qj) X("lemma1' n=%llu q=%llu j=%d g=%llu p=%llu: orders %llu, %llu != q^j", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)p, (unsigned long long)op, (unsigned long long)om);
                    if ((p - 1) % qj) X("lemma1' n=%llu q=%llu j=%d g=%llu p=%llu: q^j does not divide p-1", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)p);
                    if (!(j <= bi[i] && bi[i] <= v)) X("lemma1' n=%llu q=%llu j=%d p=%llu: b_i=%d outside [j,v]", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)p, bi[i]);
                    // image of <g> mod p^e has om = q^j elements, all killed by q^j; it is the whole
                    // q^j-torsion of (Z/p^e)^* iff that torsion has exactly q^j elements
                    if (tors[i] != qj) X("lemma1' n=%llu q=%llu j=%d g=%llu p=%llu: image of <g> is not the subgroup of order q^j", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)p);
                }
                // ---- counts over every b in [1,n-1]
                u64 *bits = calloc(words, sizeof(u64)), *lbits = NULL;
                u64 cnt = 0, cnt2 = 0, lvl = 0;
                const u32 *plv = Pw[v - j];       // b^((n-1)/q^j) = y^(q^(v-j))
                if (fullex && j < v) lbits = calloc(words, sizeof(u64));
                for (u64 b = 1; b < n; b++) {
                    int l = lev[b];
                    if (l < 0) continue;
                    int m = mem[tt[b]];
                    if (m && (l == 0 || m == 2)) { cnt++; bits[(b - 1) >> 6] |= (u64)1 << ((b - 1) & 63); if (sgn[b]) cnt2++; }
                    if (mem[plv[b]]) { lvl++; if (lbits) lbits[(b - 1) >> 6] |= (u64)1 << ((b - 1) & 63); }
                }
                C[C_bases_tested] += n - 1;
                if ((u128)L * A % Sz) X("n=%llu q=%llu j=%d: |L|*A/|S| not an integer", (unsigned long long)n, (unsigned long long)q, j);
                u64 pred = (u64)((u128)L * A / Sz);
                int eqC = ((u128)cnt * qjw1 == (u128)L), eq2 = ((u128)cnt * qjO1 == (u128)nm1);
                if (opt_lines) printf("C %llu %llu %d %d %llu %llu %llu %llu %llu %llu %d %d %llu\n", (unsigned long long)n, (unsigned long long)q, v, j, (unsigned long long)rep,
                                      (unsigned long long)cnt, (unsigned long long)pred, (unsigned long long)A, (unsigned long long)Sz, (unsigned long long)L, eqC, eq2, (unsigned long long)lvl);
                C[C_cases]++; C[j < v ? C_cases_partial : C_cases_full]++;
                if (uneq) { C[C_cases_unequal_b]++; if (j < v) C[C_cases_partial_unequal_b]++; }
                cnt_bmj[bmin - j]++; cnt_omega[omega]++;
                if (j < v) { C[fullex ? C_cases_partial_fullexists : C_cases_partial_nofull]++; if (omega >= 3) C[C_cases_omega_ge3_partial]++; }
                if (v > maxv) maxv = v;
                if (j > maxj) maxj = j;
                if (Omega > omega) C[C_cases_nonsquarefree]++;
                if (eqC) C[C_cases_eq_lemmaC]++;
                if (eq2) C[C_cases_eq_lemma2]++;
                if (cnt != pred) { C[C_count_mismatch]++; X("count n=%llu q=%llu v=%d j=%d g=%llu: brute %llu != predicted %llu", (unsigned long long)n, (unsigned long long)q, v, j, (unsigned long long)rep, (unsigned long long)cnt, (unsigned long long)pred); }
                if ((u128)cnt * qjw1 > (u128)L) { C[C_viol_lemmaC]++; X("bound(C) n=%llu q=%llu j=%d g=%llu: count %llu > |L| q^(j(1-omega))", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)cnt); }
                if ((u128)cnt * qjO1 > (u128)nm1) { C[C_viol_lemma2]++; X("bound(2') n=%llu q=%llu j=%d g=%llu: count %llu > (n-1) q^(j(1-Omega))", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)cnt); }
                double r2 = (double)cnt * (double)qjO1 / (double)nm1;
                if (r2 > tight2) { tight2 = r2; tight2_n = n; tight2_q = q; tight2_j = j; }
                if (fullex) {
                    C[C_lvl_cases]++;
                    if ((u128)lvl * qjw1 != (u128)L) { C[C_lvl_mismatch]++; X("level n=%llu q=%llu v=%d j=%d g=%llu: tested-level count %llu != |L| q^(j(1-omega))", (unsigned long long)n, (unsigned long long)q, v, j, (unsigned long long)rep, (unsigned long long)lvl); }
                }
                // ---- with the anchor at 2 at tested level 1
                u128 num = (u128)L * A * f2n, den = Sz * f2d;
                if (num % den) X("n=%llu q=%llu j=%d: prediction with 2 not an integer", (unsigned long long)n, (unsigned long long)q, j);
                u64 pred2 = (u64)(num / den);
                if (opt_lines) printf("T %llu %llu %d %llu %d %llu %llu\n", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, ex2, (unsigned long long)cnt2, (unsigned long long)pred2);
                C[C_two_cases]++;
                if (ex2) {
                    C[C_two_cases_anchor2_exists]++;
                    if ((u128)cnt2 * upow_sat(2 * qj, omega - 1) > (u128)L) { C[C_viol_two]++; X("bound with 2 n=%llu q=%llu j=%d g=%llu: %llu > |L| (2q^j)^(1-omega)", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)cnt2); }
                    if ((u128)cnt2 * upow_sat(2 * qj, Omega - 1) > (u128)nm1) { C[C_viol_two]++; X("bound(2') with 2 n=%llu q=%llu j=%d g=%llu: %llu > (n-1)(2q^j)^(1-Omega)", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)cnt2); }
                    double r2w = (double)cnt2 * (double)upow_sat(2 * qj, Omega - 1) / (double)nm1;
                    if (r2w > tight2w) { tight2w = r2w; tight2w_n = n; tight2w_q = q; tight2w_j = j; }
                }
                if (cnt2 != pred2) { C[C_two_mismatch]++; X("with 2: n=%llu q=%llu j=%d g=%llu: brute %llu != predicted %llu", (unsigned long long)n, (unsigned long long)q, j, (unsigned long long)rep, (unsigned long long)cnt2, (unsigned long long)pred2); }
                add_case(q, j, rep, 0, bits, (u64)A, (u64)Sz, j < v);
                if (lbits) add_case(q, j, rep, 1, lbits, 1, (u64)qjw1, 0);
                for (u64 k = 0; k < qj; k++) mem[elv[k]] = 0;
            }
            free(subg);
        }
    }
    // ---- pairs of anchors at two different odd primes
    for (int a = 0; a < ncases; a++)
        for (int c = a + 1; c < ncases; c++) {
            case_t *x = &cases[a], *y = &cases[c];
            if (x->q == y->q) continue;
            u64 cnt = 0, cnt2 = 0;
            for (u64 wd = 0; wd < words; wd++) {
                u64 both = x->bits[wd] & y->bits[wd];
                while (both) {
                    int bit = __builtin_ctzll(both); both &= both - 1;
                    cnt++; if (sgn[wd * 64 + bit + 1]) cnt2++;
                }
            }
            u128 num = (u128)L * x->num * y->num, den = (u128)x->den * y->den;
            if (num % den) X("pair n=%llu: prediction not an integer", (unsigned long long)n);
            u64 pred = (u64)(num / den);
            if ((num * f2n) % (den * f2d)) X("pair n=%llu: prediction with 2 not an integer", (unsigned long long)n);
            u64 pred2 = (u64)((num * f2n) / (den * f2d));
            if (opt_lines) printf("P %llu %llu %d %llu %d %llu %d %llu %d %llu %llu %llu %llu\n", (unsigned long long)n, (unsigned long long)x->q, x->j, (unsigned long long)x->rep, x->mode,
                                  (unsigned long long)y->q, y->j, (unsigned long long)y->rep, y->mode, (unsigned long long)cnt, (unsigned long long)pred, (unsigned long long)cnt2, (unsigned long long)pred2);
            C[C_pair_cases]++;
            if (x->mode == 0 && y->mode == 0) C[C_pair_cases_lifted_lifted]++;
            if (x->partial || y->partial) C[C_pair_cases_partial_involved]++;
            if (cnt != pred || cnt2 != pred2) { C[C_pair_mismatch]++; X("pair n=%llu (%llu,%d,%llu,%d) (%llu,%d,%llu,%d): %llu/%llu, with 2: %llu/%llu", (unsigned long long)n, (unsigned long long)x->q, x->j, (unsigned long long)x->rep, x->mode, (unsigned long long)y->q, y->j, (unsigned long long)y->rep, y->mode, (unsigned long long)cnt, (unsigned long long)pred, (unsigned long long)cnt2, (unsigned long long)pred2); }
            u128 d = (u128)ipow(x->q, x->j) * ipow(y->q, y->j);
            if ((u128)cnt * upow_sat(d, omega - 1) > (u128)L || (u128)cnt * upow_sat(d, Omega - 1) > (u128)nm1) { C[C_viol_pair]++; X("pair bound n=%llu d=%llu: count %llu", (unsigned long long)n, (unsigned long long)d, (unsigned long long)cnt); }
            if (ex2 && ((u128)cnt2 * upow_sat(2 * d, omega - 1) > (u128)L || (u128)cnt2 * upow_sat(2 * d, Omega - 1) > (u128)nm1)) { C[C_viol_pair]++; X("pair bound with 2 n=%llu d=%llu: count %llu", (unsigned long long)n, (unsigned long long)(2 * d), (unsigned long long)cnt2); }
        }
    for (int a = 0; a < ncases; a++) free(cases[a].bits);
    ncases = 0;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s LO HI PHI [-q] [-nofilter] [-pv2] [-part K M] [-only n]\n", argv[0]); return 2; }
    u64 LO = strtoull(argv[1], 0, 10), HI = strtoull(argv[2], 0, 10), PHI = strtoull(argv[3], 0, 10);
    u64 partk = 0, partm = 1, only = 0;
    for (int i = 4; i < argc; i++) {
        if (!strcmp(argv[i], "-q")) opt_lines = 0;
        else if (!strcmp(argv[i], "-nofilter")) opt_filter = 0;
        else if (!strcmp(argv[i], "-pv2")) opt_pv2 = 1;
        else if (!strcmp(argv[i], "-part") && i + 2 < argc) { partk = strtoull(argv[i + 1], 0, 10); partm = strtoull(argv[i + 2], 0, 10); i += 2; }
        else if (!strcmp(argv[i], "-only") && i + 1 < argc) { only = strtoull(argv[++i], 0, 10); }
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    if (only) { LO = only; HI = only + 1; if (PHI) PHI = only + 1; }
    CAP = (HI > PHI ? HI : PHI) + 8;
    if (CAP > ((u64)1 << 32)) { fprintf(stderr, "n must stay below 2^32\n"); return 2; }
    halfp = malloc(CAP * sizeof(u32)); tt = malloc(CAP * sizeof(u32)); anch = malloc(CAP * sizeof(u32)); elv = malloc(CAP * sizeof(u32));
    lev = malloc(CAP); mem = calloc(CAP, 1); vis = calloc(CAP, 1); okv = malloc(CAP); sgn = malloc(CAP);
    for (u64 n = LO | 1; n < (HI > PHI ? HI : PHI); n += 2) {
        if (n < 3) continue;
        if ((n >> 1) % partm != partk) continue;
        fac_t fn; factor(n, &fn);
        if (fn.k == 1 && fn.e[0] == 1) {
            if (n < PHI) { C[C_primes]++; do_prime(n); }
            continue;
        }
        if (n >= HI) continue;
        if (is_square(n)) continue;
        do_composite(n, &fn);
    }
    for (int i = 0; i < C_NUM; i++) if (C[i]) printf("# %s %llu\n", cname[i], (unsigned long long)C[i]);
    for (int i = 0; i < 40; i++) if (cnt_bmj[i]) printf("# cases_bminus_j_%d %llu\n", i, (unsigned long long)cnt_bmj[i]);
    for (int i = 0; i <= MAXF; i++) if (cnt_omega[i]) printf("# cases_omega_%d %llu\n", i, (unsigned long long)cnt_omega[i]);
    printf("#! max v = %d, max j = %d over the cases\n", maxv, maxj);
    printf("#! tightest count*q^(j(Omega-1))/(n-1) = %.6f at n=%llu q=%llu j=%d\n", tight2, (unsigned long long)tight2_n, (unsigned long long)tight2_q, tight2_j);
    printf("#! tightest with the anchor at 2 (level 1): count*(2q^j)^(Omega-1)/(n-1) = %.6f at n=%llu q=%llu j=%d\n", tight2w, (unsigned long long)tight2w_n, (unsigned long long)tight2w_q, tight2w_j);
    return C[C_X_lines] ? 1 : 0;
}
