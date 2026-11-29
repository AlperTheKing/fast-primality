// lemmaC_abstract.c
// Exhaustive test of Lemma C of PROOF-v2.md (Section 5) in abstract groups.
// Written from the statement in the note only.
//
//   S = prod_{i<w} Z/q^{b_i}  (written additively: "y^(q^k)" is q^k*y)
//   Gamma: every cyclic subgroup of S of order q^j whose projection to every
//          factor is injective (found by enumerating ALL cyclic subgroups of
//          order q^j and testing injectivity of each projection directly)
//   lifted condition for y (as written in the note):
//       an element with q^v*y != 0 is rejected;
//       l >= 0 least with q^(j+l)*y == 0;
//       accept iff q^l*y in Gamma and, when l >= 1, q^l*y generates Gamma.
//   claim: #accepted = A = q^j + phi(q^j) * sum_{l=1}^{b-j} q^(w*l), b = min b_i,
//          and A/|S| <= q^(j(1-w)).
//
// Two counting methods:
//   H (histogram): one pass over S records N[l][t] = #{y : l(y)=l, q^l*y = t};
//       the count for Gamma is  sum_{t in Gamma} N[0][t] + sum_{l>=1} sum_{t gen of Gamma} N[l][t].
//       This is an exact reorganisation of the enumeration, used for all configurations.
//   N (naive): for every Gamma separately, loop over every y in S and apply the
//       condition literally (no tables). Used when |S| * #Gamma <= NAIVE_LIMIT.
//
// usage: lemmaC_abstract [naive_limit]      (default 4e8)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

typedef uint64_t u64;
typedef uint32_t u32;

static int q, w, b[4], v, j;
static u32 md[4];      // q^{b_i}
static u32 qp[16];     // q^k
static u64 Ssize, Tsize; // |S|, q^{j w} = |S[q^j]|

// index of a q^j-torsion element t (t_i multiple of q^{b_i-j})
static inline u64 tidx(const u32 *t) {
    u64 id = 0;
    for (int i = w - 1; i >= 0; i--) id = id * qp[j] + t[i] / qp[b[i] - j];
    return id;
}
static inline void tfrom(u64 id, u32 *t) {
    for (int i = 0; i < w; i++) { t[i] = (u32)(id % qp[j]) * qp[b[i] - j]; id /= qp[j]; }
}
static inline int iszero(const u32 *y) { for (int i = 0; i < w; i++) if (y[i]) return 0; return 1; }
static inline void scal(u64 k, const u32 *y, u32 *r) { for (int i = 0; i < w; i++) r[i] = (u32)((k * y[i]) % md[i]); }

// literal lifted-condition pre-computation: returns l (or -1 if q^v*y != 0) and t = q^l*y
static int lift_lt(const u32 *y, u32 *t) {
    u32 z[4];
    scal(qp[v], y, z);
    if (!iszero(z)) return -1;
    int l = 0;
    for (;;) {
        scal(qp[j + l], y, z);
        if (iszero(z)) break;
        l++;
    }
    scal(qp[l], y, t);
    return l;
}

static u64 tot_cfg = 0, tot_gamma = 0, tot_mismatch = 0, tot_ineq_viol = 0, tot_eq = 0, tot_eq_gamma = 0;
static u64 tot_naive_cfg = 0, tot_naive_gamma = 0, tot_naive_mismatch = 0, tot_rejv = 0, tot_y = 0;
static u64 tot_cyc = 0, tot_ngamma_unexpected = 0;
static u64 naive_limit = 400000000ULL;

static void run_config(void) {
    qp[0] = 1; for (int k = 1; k < 16; k++) qp[k] = (k <= 10 || q == 3) ? qp[k - 1] * q : 0;
    Ssize = 1; int bmin = 99, bmax = 0, bsum = 0;
    for (int i = 0; i < w; i++) { md[i] = qp[b[i]]; Ssize *= md[i]; if (b[i] < bmin) bmin = b[i]; if (b[i] > bmax) bmax = b[i]; bsum += b[i]; }
    Tsize = 1; for (int i = 0; i < w; i++) Tsize *= qp[j];
    int nl = v - j + 1;
    u32 **N = calloc(nl, sizeof(u32 *));
    u64 rejv = 0;
    // ---- pass over S (odometer)
    u32 y[4] = {0, 0, 0, 0}, t[4];
    for (u64 c = 0; c < Ssize; c++) {
        int l = lift_lt(y, t);
        if (l < 0) rejv++;
        else {
            if (!N[l]) N[l] = calloc(Tsize, sizeof(u32));
            N[l][tidx(t)]++;
        }
        for (int i = 0; i < w; i++) { if (++y[i] < md[i]) break; y[i] = 0; }
    }
    tot_y += Ssize; tot_rejv += rejv;
    // ---- formula
    u64 phi = qp[j] - qp[j - 1];
    u64 A = qp[j], pw = 1;
    for (int l = 1; l <= bmin - j; l++) { for (int i = 0; i < w; i++) pw *= q; A += phi * pw; }
    // inequality A/|S| <= q^(j(1-w))  <=>  A * q^(j(w-1)) <= |S|
    u64 lhs = A; for (int i = 0; i < w - 1; i++) lhs *= qp[j];
    int ineq_ok = lhs <= Ssize, ineq_eq = lhs == Ssize;
    // ---- enumerate all cyclic subgroups of order q^j
    unsigned char *vis = calloc(Tsize, 1);
    unsigned char *mem = calloc(Tsize, 1);  // for the naive method
    u64 ncyc = 0, ngam = 0, mism = 0, cmin = ~0ULL, cmax = 0, nmism = 0, ngam_naive = 0;
    u64 expected_ngam = 1; for (int i = 0; i < w - 1; i++) expected_ngam *= phi;
    int do_naive = (Ssize * expected_ngam <= naive_limit);
    u32 g[4], x[4], z[4];
    u64 *gidx = malloc(sizeof(u64) * qp[j]);
    for (u64 id = 0; id < Tsize; id++) {
        if (vis[id]) continue;
        tfrom(id, g);
        scal(qp[j - 1], g, z);
        if (iszero(z)) continue;          // order < q^j
        // g has order exactly q^j (q^j*g = 0 by construction of the torsion index, checked here)
        scal(qp[j], g, z);
        if (!iszero(z)) { fprintf(stderr, "internal: torsion index wrong\n"); exit(2); }
        ncyc++;
        // elements k*g and generator flags
        for (u32 k = 0; k < qp[j]; k++) {
            scal(k, g, x);
            gidx[k] = tidx(x);
            scal((u64)k * qp[j - 1], g, z);   // order q^j  <=>  q^(j-1)*(k g) != 0
            if (!iszero(z)) vis[gidx[k]] = 1;
        }
        // injectivity of each projection: kernel of k*g -> k*g_i on Gamma trivial
        int inj = 1;
        for (int i = 0; i < w && inj; i++)
            for (u32 k = 1; k < qp[j]; k++)
                if (((u64)k * g[i]) % md[i] == 0) { inj = 0; break; }
        if (!inj) continue;
        ngam++;
        // histogram count
        u64 cnt = 0;
        for (u32 k = 0; k < qp[j]; k++) {
            scal((u64)k * qp[j - 1], g, z);
            int gen = !iszero(z);
            if (N[0]) cnt += N[0][gidx[k]];
            if (gen) for (int l = 1; l < nl; l++) if (N[l]) cnt += N[l][gidx[k]];
        }
        if (cnt != A) { mism++; if (mism <= 5) printf("  MISMATCH q=%d w=%d b=(%d,%d,%d) v=%d j=%d gamma=(%u,%u,%u): count=%llu A=%llu\n", q, w, b[0], w > 1 ? b[1] : 0, w > 2 ? b[2] : 0, v, j, g[0], w > 1 ? g[1] : 0, w > 2 ? g[2] : 0, (unsigned long long)cnt, (unsigned long long)A); }
        if (cnt < cmin) cmin = cnt;
        if (cnt > cmax) cmax = cnt;
        // naive count: literal loop over all of S for this Gamma
        if (do_naive) {
            for (u32 k = 0; k < qp[j]; k++) {
                // generator test here by brute force: the multiples of x = k*g run through all of Gamma
                scal(k, g, x);
                u32 xx[4] = {0, 0, 0, 0}; u32 ord = 0;
                do { for (int i = 0; i < w; i++) xx[i] = (xx[i] + x[i]) % md[i]; ord++; } while (!iszero(xx));
                mem[gidx[k]] = (ord == qp[j]) ? 2 : 1;
            }
            u64 cn = 0; u32 yy[4] = {0, 0, 0, 0}, tt[4];
            for (u64 c = 0; c < Ssize; c++) {
                int l = lift_lt(yy, tt);
                if (l >= 0) {
                    // is tt a q^j-torsion element? (needed before using the torsion index)
                    scal(qp[j], tt, z);
                    if (iszero(z)) {
                        int m = mem[tidx(tt)];
                        if (m && (l == 0 || m == 2)) cn++;
                    }
                }
                for (int i = 0; i < w; i++) { if (++yy[i] < md[i]) break; yy[i] = 0; }
            }
            for (u32 k = 0; k < qp[j]; k++) mem[gidx[k]] = 0;
            ngam_naive++;
            if (cn != cnt || cn != A) { nmism++; if (nmism <= 5) printf("  NAIVE MISMATCH q=%d w=%d b=(%d,%d,%d) v=%d j=%d: naive=%llu hist=%llu A=%llu\n", q, w, b[0], w > 1 ? b[1] : 0, w > 2 ? b[2] : 0, v, j, (unsigned long long)cn, (unsigned long long)cnt, (unsigned long long)A); }
        }
    }
    printf("q=%d w=%d b=(%d,%d,%d) v=%d j=%d |S|=%llu cyc=%llu Gamma=%llu%s A=%llu count[min,max]=[%llu,%llu] mismatch=%llu ineq=%s%s rejv=%llu naive=%s",
           q, w, b[0], w > 1 ? b[1] : 0, w > 2 ? b[2] : 0, v, j, (unsigned long long)Ssize, (unsigned long long)ncyc,
           (unsigned long long)ngam, ngam == expected_ngam ? "" : "(!=phi^(w-1))", (unsigned long long)A,
           (unsigned long long)cmin, (unsigned long long)cmax, (unsigned long long)mism,
           ineq_ok ? "ok" : "VIOLATED", ineq_eq ? "(=)" : "", (unsigned long long)rejv, do_naive ? "" : "skipped\n");
    if (do_naive) printf("%llu/%llu\n", (unsigned long long)(ngam_naive - nmism), (unsigned long long)ngam_naive);
    tot_cfg++; tot_gamma += ngam; tot_mismatch += mism; tot_cyc += ncyc;
    if (!ineq_ok) tot_ineq_viol++;
    if (ineq_eq) { tot_eq++; tot_eq_gamma += ngam; }
    if (ngam != expected_ngam) tot_ngamma_unexpected++;
    if (do_naive) { tot_naive_cfg++; tot_naive_gamma += ngam_naive; tot_naive_mismatch += nmism; }
    for (int l = 0; l < nl; l++) free(N[l]);
    free(N); free(vis); free(mem); free(gidx);
}

int main(int argc, char **argv) {
    if (argc > 1) naive_limit = strtoull(argv[1], 0, 10);
    static const int qs[3] = {3, 5, 7};
    for (int qi = 0; qi < 3; qi++) {
        q = qs[qi];
        for (w = 1; w <= 3; w++) {
            int nb = 1; for (int i = 0; i < w; i++) nb *= 3;
            for (int code = 0; code < nb; code++) {
                int c = code, bmin = 99, bmax = 0;
                for (int i = 0; i < w; i++) { b[i] = 1 + c % 3; c /= 3; if (b[i] < bmin) bmin = b[i]; if (b[i] > bmax) bmax = b[i]; }
                for (int dv = 0; dv <= 1; dv++) {
                    v = bmax + dv;
                    for (j = 1; j <= bmin; j++) run_config();
                }
            }
        }
    }
    printf("TOTAL configurations (q,w,b,v,j)=%llu  (config,Gamma) pairs=%llu  cyclic subgroups of order q^j examined=%llu\n",
           (unsigned long long)tot_cfg, (unsigned long long)tot_gamma, (unsigned long long)tot_cyc);
    printf("TOTAL elements y visited (histogram pass)=%llu  rejected by q^v*y!=0: %llu\n", (unsigned long long)tot_y, (unsigned long long)tot_rejv);
    printf("TOTAL count!=A: %llu   inequality violated in %llu configurations   inequality attained with equality in %llu configurations (%llu (config,Gamma) pairs)\n",
           (unsigned long long)tot_mismatch, (unsigned long long)tot_ineq_viol, (unsigned long long)tot_eq, (unsigned long long)tot_eq_gamma);
    printf("TOTAL configurations with #Gamma != phi(q^j)^(w-1): %llu\n", (unsigned long long)tot_ngamma_unexpected);
    printf("NAIVE method: %llu configurations, %llu (config,Gamma) pairs, mismatches %llu (limit |S|*#Gamma <= %llu)\n",
           (unsigned long long)tot_naive_cfg, (unsigned long long)tot_naive_gamma, (unsigned long long)tot_naive_mismatch, (unsigned long long)naive_limit);
    return (tot_mismatch || tot_ineq_viol || tot_naive_mismatch) ? 1 : 0;
}
