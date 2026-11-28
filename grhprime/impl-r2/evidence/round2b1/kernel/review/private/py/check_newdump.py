#!/usr/bin/env python3
"""Independent check (Python integers only) of the state built by Modulus::new.

Input: the text dump written by `harness_wb newdump` (lines 'M ...' and 'I ...').
Checks, for every modulus N of k limbs:
  * regime: top bit set -> M = N; else c_est = floor((2^128-1)/(d2+1)) from the top two limbs d2;
    c_est >= 3 -> M = s*N with s = largest odd <= c_est; else shift1 with M = N;
  * scaled:  M odd, M < B^k, top bit of M set, s >= 3;
  * shift1:  B^k/4 <= M < B^k/2 and d2 >= (2^128-1)//3 (so the lower band edge is B^k/3 - B^(k-2)/3);
  * inv4 = -M^(-1) mod B^4;  ip = +M^(-1) mod B^k exactly when k >= 57, else empty;
  * r_mod_m = B^k mod M (k limbs);  m_norm_hi = top limb of M (or of 2M for shift1) >= 2^63;
  * d1 = m_norm_hi + 1 mod B;  v1 = floor((B^2-1)/d1) - B (0 when d1 == 0);
  * d1 * B^(k-1) > M (or 2M): the upper-bound property the quotient estimates rely on.
Lines 'I': neg_modinv_4 on a 1..6-limb odd value (2 and 3 limbs are zero-padded):
  inv4 == -(m mod B^4)^(-1) mod B^4.
"""
import sys

B = 1 << 64
B4 = 1 << 256
fails = 0
counts = {}


def cnt(key):
    counts[key] = counts.get(key, 0) + 1


def check(cond, what, line):
    global fails
    if not cond:
        fails += 1
        if fails <= 20:
            print("FAIL", what, line.strip()[:400], flush=True)


def H(s):
    return int(s, 16)


nlines = 0
for line in open(sys.argv[1]):
    nlines += 1
    p = line.split()
    if p[0] == "I":
        L = int(p[1])
        mm = H(p[2])
        inv = sum(int(x, 16) << (64 * i) for i, x in enumerate(p[3].split(",")))
        a = mm % B4
        check((a * inv) % B4 == B4 - 1, "neg_modinv_4", line)
        cnt("I neg_modinv_4 len=%d" % L)
        continue
    k = int(p[1])
    n = H(p[3])
    m = H(p[4])
    scaled = p[5] == "1"
    shift1 = p[6] == "1"
    inv = sum(int(x, 16) << (64 * i) for i, x in enumerate(p[7].split(",")))
    ip = p[8]
    rr = p[9]
    d1 = H(p[10])
    v1 = H(p[11])
    R = 1 << (64 * k)
    check(n % 2 == 1 and (n >> (64 * (k - 1))) != 0 and n < R, "input N shape", line)
    top = n >> (64 * (k - 1))
    if top >> 63:
        check(m == n and not scaled and not shift1, "normalized N: M = N", line)
        reg = "normal"
    else:
        d2 = n >> (64 * (k - 2))
        c = (2**128 - 1) // (d2 + 1)
        if c >= 3:
            s = c if c % 2 else c - 1
            check(scaled and not shift1 and m == s * n, "scaled: M = s*N with s = largest odd <= c_est", line)
            check(m < R and m % 2 == 1 and (m >> (64 * k - 1)) == 1 and s >= 3, "scaled M odd, < B^k, normalized", line)
            smax = (R - 1) // n
            if smax % 2 == 0:
                smax -= 1
            cnt("scaled: s == largest odd s' with s'N < B^k" if s == smax else "scaled: s < largest odd s' (by %s)" % ("2" if smax - s == 2 else ">2"))
            reg = "scaled"
        else:
            check(shift1 and not scaled and m == n, "shift1: M = N", line)
            check((m >> (64 * k - 2)) == 1, "shift1: B^k/4 <= M < B^k/2", line)
            check(d2 >= (2**128 - 1) // 3, "shift1: d2 >= (2^128-1)/3", line)
            reg = "shift1"
    check((m * inv) % B4 == B4 - 1, "inv4 == -M^-1 mod B^4", line)
    if k >= 57:
        L, hv = ip.split(":")
        check(int(L) == k and (m * H(hv)) % R == 1, "ip == +M^-1 mod B^k", line)
    else:
        check(ip == "-", "ip empty below 57 limbs", line)
    L, hv = rr.split(":")
    check(int(L) == k and H(hv) == R % m, "r_mod_m == B^k mod M", line)
    mnh = (m >> (64 * (k - 1))) if not shift1 else ((2 * m) >> (64 * (k - 1)))
    check((mnh >> 63) == 1 and mnh < B, "m_norm_hi normalized", line)
    check(d1 == (mnh + 1) % B, "d1 == m_norm_hi + 1 mod B", line)
    check(v1 == ((B * B - 1) // d1 - B if d1 else 0), "v1 == floor((B^2-1)/d1) - B", line)
    if d1:
        check(d1 * B ** (k - 1) > (2 * m if shift1 else m), "d1*B^(k-1) > M (2M)", line)
    kb = "k=2..16" if k <= 16 else ("k=17..59" if k < 60 else ("k=60..130" if k <= 130 else ("k=131..600" if k <= 600 else "k=1024/2048")))
    cnt("M %s %s%s" % (kb, reg, " d1==0" if d1 == 0 else ""))

print("lines", nlines, "FAILURES", fails)
for key in sorted(counts):
    print("  %-60s %d" % (key, counts[key]))
sys.exit(1 if fails else 0)
