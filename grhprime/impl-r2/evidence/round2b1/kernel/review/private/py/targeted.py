"""Targeted white-box and black-box tests of the small regime (k = 2..16).

usage: python3 targeted.py [SECTION ...]     (default: all sections)
Every section prints one summary line "SECTION name: ... failures=F"; failures are printed in hex.
The white-box library is wb.LIB_PATH (env WB_LIB); the black-box library (verbatim crate copy,
public API only) is env BB_LIB (default ../bb/target/release/libbbk.dylib).
"""
import ctypes as C
import os
import random
import sys
import time
import zlib

import model
import wb

B = 1 << 64
B2 = B * B
THIRD2 = model.THIRD2
KS = list(range(2, 17))

HERE = os.path.dirname(os.path.abspath(__file__))
BB_PATH = os.environ.get("BB_LIB", os.path.join(HERE, "..", "bb", "target", "release", "libbbk.dylib"))
bb = C.CDLL(BB_PATH)
bb.bb_mod_new.argtypes = [C.c_size_t, wb.P]
bb.bb_mod_new.restype = C.c_void_p
bb.bb_mod_free.argtypes = [C.c_void_p]
bb.bb_mod_pow.argtypes = [C.c_void_p, C.c_uint64, wb.P, C.c_size_t, wb.P]

FAILS = []


def fail(*a):
    FAILS.append(a)
    if len(FAILS) <= 60:
        print("FAIL", *[hex(x) if isinstance(x, int) and not isinstance(x, bool) else x for x in a], flush=True)


class BBMod:
    def __init__(self, n, k):
        self.k = k
        self.p = bb.bb_mod_new(k, wb.limbs(n, k))

    def pow(self, b, e_limbs):
        out = (wb.U64 * self.k)()
        for i in range(self.k):
            out[i] = 0xDEADBEEFDEADBEEF
        bb.bb_mod_pow(self.p, b, wb.arr(e_limbs), len(e_limbs), out)
        return wb.val(out)

    def __del__(self):
        if getattr(self, "p", None):
            bb.bb_mod_free(self.p)
            self.p = None


def e_int(el):
    v = 0
    for i in range(len(el) - 1, -1, -1):
        v = (v << 64) | el[i]
    return v


def check_pow_both(n, k, cases, tag):
    """cases: list of (b, e_limbs). Checks white-box pow_limb and verbatim pow_limb against pow()."""
    w = wb.Mod(n, k)
    v = BBMod(n, k)
    cnt = 0
    for b, el in cases:
        want = pow(b, e_int(el), n)
        g1 = w.pow(b, el)
        g2 = v.pow(b, el)
        if g1 != want or g2 != want:
            fail(tag, "k=%d" % k, "N", n, "b", b, "e", e_int(el), "elen=%d" % len(el), "wb", g1, "bb", g2,
                 "want", want)
        cnt += 1
    return cnt


def check_kernel_direct(n, k, f, cases, tag):
    """Direct pow_k_bin / pow_k_win against pow(b, e, M) (output is mod the working modulus)."""
    M = f["M"]
    cnt = 0
    for b, el in cases:
        while len(el) > 1 and el[-1] == 0:
            el = el[:-1]
        want = pow(b, e_int(el), M)
        got = wb.kernel(False, f, k, b, el)
        if got != want:
            fail(tag + "-bin", "k=%d" % k, "M", M, "b", b, "e", e_int(el), "got", got, "want", want)
        cnt += 1
        if b <= 2642245:
            got = wb.kernel(True, f, k, b, el)
            if got != want:
                fail(tag + "-win", "k=%d" % k, "M", M, "b", b, "e", e_int(el), "got", got, "want", want)
            cnt += 1
    return cnt


def mk(k, d2, low):
    """N = d2 * B^(k-2) + low (k >= 3) or N = d2 (k = 2), forced odd."""
    if k == 2:
        return d2 | 1
    return ((d2 << (64 * (k - 2))) | (low % (1 << (64 * (k - 2))))) | 1


def low_patterns(k, rng):
    if k == 2:
        return [0]
    L = 64 * (k - 2)
    return [0, 1, (1 << L) - 1, rng.getrandbits(L), int("10" * (L // 2), 2), (1 << L) // 3,
            (1 << (L - 1))]


D2_C = [3, 4, 5, 6, 7, 8, 9, 10, 11, 15, 16, 17, 31, 32, 33, 255, 256, 257, 65535, 65536, 65537,
        (1 << 32) - 1, 1 << 32, (1 << 32) + 1, (1 << 63) - 1, 1 << 63, (1 << 63) + 1, B - 3, B - 2, B - 1]


def d2_values(rng):
    vals = set()
    for c in D2_C + [rng.randrange(3, B) for _ in range(6)] + [rng.randrange(3, 1000) for _ in range(6)]:
        hi = (B2 - 1) // c - 1        # largest d2 with c_est = c
        lo = (B2 - 1) // (c + 1)      # smallest d2 with c_est = c
        for d in (-2, -1, 0, 1, 2):
            for base in (hi, lo):
                v = base + d
                if B <= v < B2 // 2:
                    vals.add(v)
    for v in (THIRD2 - 2, THIRD2 - 1, THIRD2, THIRD2 + 1, THIRD2 + 2, B, B + 1, 2 * B - 1, 2 * B,
              (1 << 126), (1 << 126) - 1, (1 << 126) + 1, (1 << 127) - 1, (1 << 127) - 2,
              ((1 << 63) - 1) << 64 | (1 << 63), 0x5555555555555555 << 64, (0x5555555555555555 << 64) | THIRD2 % B - 1):
        if B <= v < B2 // 2:
            vals.add(v)
    return sorted(vals)


def sec_modulus(rng):
    """Modulus::new at every scaling and band boundary: flags, M = scale*N, normalization,
    inv4, d1, v1, R mod M (model.check_modulus), then pow_limb on each such modulus."""
    nm = 0
    npow = 0
    classes = {"norm": 0, "band": 0, "scaled": 0}
    below_third = 0
    for k in KS:
        d2s = d2_values(rng)
        tops = [(1 << 63), (1 << 63) + 1, B - 1, B - 2, rng.randrange(1 << 63, B)]
        mods = []
        for d2 in d2s:
            for low in low_patterns(k, rng):
                mods.append(mk(k, d2, low))
        for top in tops:
            for low in low_patterns(k, rng):
                mods.append(mk(k, (top << 64) | rng.choice([0, 1, B - 1, rng.getrandbits(64)]), low))
        for n in mods:
            if n.bit_length() > 64 * k or (n >> (64 * (k - 1))) == 0:
                continue
            f = wb.modulus(n, k)
            errs = model.check_modulus(n, k, f)
            nm += 1
            if errs:
                fail("modulus", "k=%d" % k, n, errs)
            if f["shift1"]:
                classes["band"] += 1
                if 3 * n < (1 << (64 * k)):
                    below_third += 1
            elif f["scaled"]:
                classes["scaled"] += 1
            else:
                classes["norm"] += 1
        # pow on a sample of the boundary moduli
        sample = rng.sample(mods, min(len(mods), 40 if k <= 8 else 16))
        for n in sample:
            if (n >> (64 * (k - 1))) == 0:
                continue
            cases = []
            for b in (2, 3, 17, 565, 2642245, 2642246, (1 << 63), B - 1, rng.randrange(2, B)):
                cases.append((b, wb.int_to_limbs(n - 1)))
                cases.append((b, [rng.getrandbits(64) | 1]))
                cases.append((b, wb.int_to_limbs(rng.getrandbits(64 * k) | 1)))
            npow += check_pow_both(n, k, cases, "modulus-pow")
    print("SECTION modulus: moduli=%d %s band_below_Bk/3=%d pow_checks=%d failures=%d"
          % (nm, classes, below_third, npow, len(FAILS)), flush=True)


def sec_scale_math(rng):
    """Pure integer check of the scaling claims for every c_est in [3, 2*10^5] and sampled large c:
    at both ends of the d2 range with c_est = c, scale*d2 >= B^2/2 (normalized) and
    scale*(d2+1) <= B^2 (M < B^k). Independent of k because N in [d2 B^(k-2), (d2+1) B^(k-2))."""
    bad = 0
    cnt = 0
    cs = list(range(3, 200001)) + [rng.randrange(3, B) for _ in range(200000)] + \
        [B - 1 - i for i in range(1000)] + [(1 << 32) + i for i in range(-500, 500)]
    for c in cs:
        lo = (B2 - 1) // (c + 1)
        hi = (B2 - 1) // c - 1
        lo = max(lo, B)
        if lo > hi or hi >= B2 // 2:
            # c values not reachable with top limb >= 1 and top bit clear
            continue
        s = c if c & 1 else c - 1
        for d2 in (lo, hi):
            if (B2 - 1) // (d2 + 1) != c:
                bad += 1
            if not (s * d2 >= B2 // 2 and s * (d2 + 1) <= B2):
                bad += 1
                fail("scale-math", "c", c, "d2", d2)
        cnt += 1
    print("SECTION scale_math: c values=%d failures=%d" % (cnt, bad), flush=True)


def sec_band_edge(rng):
    """Band moduli below B^k/3 (d2 = (B^2-1)/3 exactly, small low part): shift1 path with x >= 3M,
    three pre-subtractions in mul1_fixed<SHIFT1>; and pow_limb on such moduli."""
    cnt = 0
    three = 0
    for k in KS[1:]:  # k >= 3 (k = 2 has no low part)
        for low in (1, 3, 0x10001, (1 << 64) + 1, rng.getrandbits(64 * (k - 2) - 3) | 1):
            n = mk(k, THIRD2, low)
            BK = 1 << (64 * k)
            f = wb.modulus(n, k)
            if not f["shift1"] or 3 * n >= BK:
                fail("band-edge-not-shift1", k, n)
                continue
            M = f["M"]
            for x in (BK - 1, BK - 2, 3 * M, 3 * M + 1, BK - 1 - rng.randrange(1 << 32), 3 * M - 1):
                if x >= BK:
                    continue
                for b in (2, 3, 2642245, 2642246, B - 1, 1 << 63, rng.randrange(2, B)):
                    st = model.Mul1Stats()
                    want, err = model.mul1_model(x, b, M, k, True, f["d1"], f["v1"], st)
                    got = wb.mul1(True, x, b, M, f["d1"], f["v1"], k)
                    if err or got != want or not model.mul1_spec_ok(x, b, got, M, k):
                        fail("band-edge-mul1", k, M, x, b, got, want, err)
                    if st.pre_sub[3]:
                        three += 1
                    cnt += 1
            cases = [(b, el) for b in (2, 3, 5, 2642245, 2642246, B - 1)
                     for el in ([3], [B - 1], wb.int_to_limbs(n - 1), wb.int_to_limbs((n - 1) // 2),
                                [rng.getrandbits(64) | 1, rng.getrandbits(64)])]
            cnt += check_pow_both(n, k, cases, "band-edge-pow")
            cnt += check_kernel_direct(n, k, f, cases, "band-edge-kernel")
    print("SECTION band_edge: checks=%d mul1_calls_with_3_presubtractions=%d failures=%d"
          % (cnt, three, len(FAILS)), flush=True)


def sec_window_exhaustive(rng):
    """build_small_base_window(b) for EVERY b in [2, 2642245] against Python integers, plus the
    window-size thresholds and the one-limb bound of the largest odd power."""
    t0 = time.time()
    bad = 0
    out = (wb.U64 * 33)()
    lib = wb.lib
    zeros = [0] * 32
    for b in range(2, 2642246):
        lib.wb_window(b, out)
        got = out[0:33]
        ew = 6 if b == 2 else 5 if b == 3 else 4 if b <= 17 else 3 if b <= 565 else 2
        cnt = 1 << (ew - 1)
        b2 = b * b
        want = [ew] + [b * b2 ** j for j in range(cnt)] + zeros[cnt:]
        if got != want:
            bad += 1
            fail("window", b, got, want)
    # the largest odd power of every (base range, w) pair fits one limb; the thresholds 565 and
    # 2642245 are tight, 17 and 3 are not the largest possible but are safe
    lims = {}
    for (bmax, w) in ((2, 6), (3, 5), (17, 4), (565, 3), (2642245, 2)):
        top = bmax ** ((1 << w) - 1)
        nxt = (bmax + 1) ** ((1 << w) - 1)
        lims[bmax] = (top < B, nxt < B, hex(B - 1 - top))
        if not top < B:
            bad += 1
            fail("window-limb-bound", bmax, w)
    print("SECTION window_exhaustive: bases=2..2642245 (bmax: fits, next_fits, margin)=%s seconds=%.0f failures=%d"
          % (lims, time.time() - t0, bad), flush=True)


THRESH_BASES = [2, 3, 4, 5, 16, 17, 18, 19, 20, 564, 565, 566, 567, 2642244, 2642245, 2642246, 2642247,
                (1 << 32) - 1, 1 << 32, (1 << 63) - 1, 1 << 63, (1 << 63) + 1, B - 2, B - 1]


def gen_mod(rng, k, cls):
    BK = 1 << (64 * k)
    while True:
        if cls == "norm":
            n = rng.randrange(BK // 2, BK) | 1
        elif cls == "band":
            n = rng.randrange((THIRD2 << (64 * (k - 2))), BK // 2) | 1
        elif cls == "scaled":
            n = rng.randrange(1 << (64 * (k - 1)), THIRD2 << (64 * (k - 2))) | 1
        elif cls == "top1":
            n = (1 << (64 * (k - 1))) | rng.getrandbits(64 * (k - 1)) | 1
        elif cls == "allones":
            n = BK - 1
        elif cls == "topbitmin":
            n = (BK // 2) + 1
        elif cls == "d1zero_band":
            n = ((((1 << 63) - 1) << 64 | (1 << 63) | rng.getrandbits(63)) << (64 * (k - 2))) | rng.getrandbits(64 * (k - 2)) | 1
        else:
            raise ValueError(cls)
        if n >> (64 * (k - 1)):
            return n


CLASSES = ["norm", "band", "scaled", "top1", "allones", "topbitmin", "d1zero_band"]


def sec_thresholds(rng):
    """Bases on both sides of every window threshold, all k, all modulus classes, through pow_limb
    (dispatch, white-box and verbatim) and through the direct bin/win kernels."""
    cnt = 0
    for k in KS:
        for cls in CLASSES:
            for _ in range(2 if k <= 8 else 1):
                n = gen_mod(rng, k, cls)
                f = wb.modulus(n, k)
                exps = [[1], [2], [3], [5], [63], [64], [65], [B - 1], [0, 1], [1, 1],
                        wb.int_to_limbs(n - 1), wb.int_to_limbs((n - 1) // 2),
                        [rng.getrandbits(64) for _ in range(k)],
                        [0x5555555555555555] * k, [0xAAAAAAAAAAAAAAAA] * (k + 1)]
                exps = [e if any(e) else [1] for e in exps]
                cases = [(b, el) for b in THRESH_BASES for el in exps]
                cnt += check_pow_both(n, k, cases, "thresh-pow")
                cnt += check_kernel_direct(n, k, f, cases[::3], "thresh-kernel")
    print("SECTION thresholds: checks=%d failures=%d" % (cnt, len(FAILS)), flush=True)


def window_stress_exps(rng, nbits):
    """Exponents whose bit patterns sit on window boundaries for w = 2..6."""
    out = []
    for w in range(2, 7):
        for gap in (w - 1, w, w + 1, 2 * w):
            v = 0
            p = 0
            while p < nbits:
                v |= 1 << p
                p += gap
            out.append(v)
            out.append(v | (v << 1))
        runs = 0
        p = 0
        while p < nbits:
            runs |= ((1 << w) - 1) << p
            p += 2 * w + 1
        out.append(runs)
    return out


def sec_exponents(rng):
    """Exponent scanning: leading zero limbs, 1, 2, powers of two, all-ones, window-boundary
    patterns, exponents shorter and longer than the modulus; exp_bit_len and get_bit."""
    cnt = 0
    # unit checks of exp_bit_len / get_bit
    for _ in range(20000):
        L = rng.randrange(1, 40)
        el = [rng.choice([0, 1, B - 1, 1 << 63, rng.getrandbits(64)]) for _ in range(L)]
        v = e_int(el)
        if wb.exp_bit_len(el) != v.bit_length():
            fail("exp_bit_len", el)
        if v:
            for idx in {0, v.bit_length() - 1, rng.randrange(v.bit_length())}:
                if wb.get_bit(el, idx) != (v >> idx) & 1:
                    fail("get_bit", el, idx)
        cnt += 1
    for k in KS:
        for cls in ("norm", "band", "scaled", "allones", "d1zero_band"):
            n = gen_mod(rng, k, cls)
            f = wb.modulus(n, k)
            vals = []
            maxbits = 64 * (3 * k + 2)
            step = 1 if k <= 3 else 7 if k <= 8 else 13
            vals += [1 << j for j in range(0, maxbits, step)]
            vals += [(1 << j) - 1 for j in range(1, maxbits, step)]
            vals += [(1 << j) + 1 for j in range(1, maxbits, 3 * step)]
            vals += window_stress_exps(rng, 64 * k)
            vals += [n - 1, (n - 1) // 2, n, n + 1, (1 << (64 * k)) - 1, (1 << (64 * (2 * k))) - 1]
            el_list = []
            for v in vals:
                el = wb.int_to_limbs(v)
                el_list.append(el)
                if rng.random() < 0.3:
                    el_list.append(el + [0] * rng.randrange(1, 4))  # leading zero limbs
            el_list += [[1, 0], [1, 0, 0, 0], [2, 0, 0], [0, 1, 0], [0, 0, 1, 0, 0], [B - 1, 0]]
            bases = [2, 3, 17, 18, 565, 566, 2642245, 2642246, B - 1, 1 << 63, rng.randrange(2, B)]
            cases = []
            for el in el_list:
                for b in rng.sample(bases, 3):
                    cases.append((b, el))
            cnt += check_pow_both(n, k, cases, "exp-pow")
            cnt += check_kernel_direct(n, k, f, cases[::4], "exp-kernel")
    print("SECTION exponents: checks=%d failures=%d" % (cnt, len(FAILS)), flush=True)


def sec_mul1_adversarial(rng):
    """Search for mul1_fixed inputs that maximize the final corrections, the quotient gap
    floor(bx/M) - q, the u128 accumulator u1*v1 + top, and the conditional subtraction;
    the worst cases found are run through the kernel routine."""
    report = {}
    for shift1 in (False, True):
        for k in (2, 3, 4, 8, 16):
            BK = 1 << (64 * k)
            best = {"corr": (-1, None), "qgap": (-1, None), "acc": (-1, None), "r": (-1, None)}
            ncalls = 0
            for it in range(6000 if k <= 4 else 2000):
                # moduli: top limb near the ends of its range, low limbs zero or all ones
                if not shift1:
                    mh = rng.choice([1 << 63, (1 << 63) + 1, (1 << 63) + rng.randrange(1 << 20), B - 2, B - 1,
                                     rng.randrange(1 << 63, B)])
                else:
                    mh = rng.choice([0x5555555555555555, 0x5555555555555556, (1 << 63) - 1, (1 << 63) - 2,
                                     0x6000000000000000, rng.randrange(0x5555555555555555, 1 << 63)])
                lowm = rng.choice([0, 1, (1 << (64 * (k - 1))) - 1, rng.getrandbits(64 * (k - 1)),
                                   1 << (64 * (k - 1) - 1)])
                M = (mh << (64 * (k - 1))) | lowm | 1
                if shift1 and M < (THIRD2 << (64 * (k - 2))):
                    M = (THIRD2 << (64 * (k - 2))) | 1
                f = wb.modulus(M, k)
                if f["shift1"] != (1 if shift1 else 0) or f["M"] != M:
                    continue
                d1, v1 = f["d1"], f["v1"]
                for _ in range(8):
                    sel = rng.randrange(8)
                    if sel == 0:
                        x = M - 1 - rng.randrange(1 << 16)
                    elif sel == 1:
                        x = BK - 1 - rng.randrange(1 << 16)
                    elif sel == 2:
                        x = (M - rng.randrange(1, 1 << 8)) | ((1 << (64 * (k - 2))) - 1)
                    elif sel == 3:
                        x = rng.randrange(M, BK)
                    elif sel == 4:
                        x = ((M >> (64 * (k - 2))) << (64 * (k - 2))) | ((1 << (64 * (k - 2))) - 1)
                    elif sel == 5:
                        x = (2 * M - 1) % BK
                    elif sel == 6:
                        x = M + rng.randrange(1 << 16)
                    else:
                        x = rng.randrange(BK)
                    if not 0 <= x < BK:
                        continue
                    b = rng.choice([B - 1, B - 2, 1 << 63, (1 << 63) + 1, B - 1 - rng.randrange(1 << 20),
                                    rng.randrange(2, B)])
                    st = model.Mul1Stats()
                    want, err = model.mul1_model(x, b, M, k, shift1, d1, v1, st)
                    if err:
                        fail("mul1-adv-model", shift1, k, M, x, b, err)
                        continue
                    corr = max(i for i in range(16) if st.corr[i])
                    qg = max(i for i in range(16) if st.qgap[i])
                    acc = B2 - 1 - st.min_mulv_headroom if st.min_mulv_headroom < B2 else 0
                    r = st.max_r_over_M
                    for key, v in (("corr", corr), ("qgap", qg), ("acc", acc), ("r", r)):
                        if v > best[key][0]:
                            best[key] = (v, (M, x, b, d1, v1))
                    if rng.random() < 0.05:
                        got = wb.mul1(shift1, x, b, M, d1, v1, k)
                        ncalls += 1
                        if got != want or not model.mul1_spec_ok(x, b, got, M, k):
                            fail("mul1-adv", shift1, k, M, x, b, got, want)
            for key, (v, inp) in best.items():
                if inp is None:
                    continue
                M, x, b, d1, v1 = inp
                want, err = model.mul1_model(x, b, M, k, shift1, d1, v1)
                got = wb.mul1(shift1, x, b, M, d1, v1, k)
                ncalls += 1
                if err or got != want or not model.mul1_spec_ok(x, b, got, M, k):
                    fail("mul1-adv-best", shift1, k, key, M, x, b, got, want, err)
            report[("S" if shift1 else "N", k)] = {
                "max_corrections": best["corr"][0], "max_qgap": best["qgap"][0],
                "max_acc_over_2^128": (best["acc"][0] / B2), "acc_headroom_min": B2 - 1 - best["acc"][0],
                "max_r_over_M": round(best["r"][0], 4), "kernel_calls": ncalls}
            wcase = best["corr"][1]
            if wcase is not None:
                report[("S" if shift1 else "N", k)]["worst_corr_input"] = (hex(wcase[0]), hex(wcase[1]), hex(wcase[2]))
    for key, v in report.items():
        print("  mul1-adv", key, v, flush=True)
    print("SECTION mul1_adversarial: failures=%d" % len(FAILS), flush=True)


def sec_redc_extremes(rng):
    """Montgomery reduction (2-way for all k, 4-way for k = 4, 8, 12, 16) on inputs at the
    proved bounds: S = (T + QM)/B^k = B^k + M - 1 (maximum), T = B^2k - 1, T = x (exit form) for
    x in {0, 1, M-1, M, M+1, 2M, B^k-1}, M = 1 mod B^4 (inverse limbs all ones), squares of B^k - 1."""
    cnt = 0
    hit_max = 0
    for k in KS:
        BK = 1 << (64 * k)
        mods = [gen_mod(rng, k, c) for c in ("norm", "band", "allones", "topbitmin", "d1zero_band")]
        mods += [(BK // 2) + 1, BK // 2 + (1 << 256) + 1 if k > 4 else BK // 2 + 1, BK - (1 << 64) + 1,
                 (BK // 2) | ((1 << 256) - 1) if k > 4 else BK - 1]
        for M in mods:
            f = wb.modulus(M, k)
            if f["M"] != M:
                continue
            inv4 = f["inv4"]
            Ts = []
            for s in (0, 1, 2, rng.randrange(1 << 32)):
                Ts.append(((BK - 1 - s) * BK + M) % (BK * BK))
            Ts += [BK * BK - 1, 0, 1, M, M * BK, (M - 1) ** 2, (BK - 1) ** 2, (BK - 1) * BK, BK - 1]
            Ts += [x for x in (0, 1, M - 1, M, M + 1, (2 * M) % BK, BK - 1)]
            Ts += [rng.randrange(BK * BK) for _ in range(20)]
            Ts += [((BK - 1 - rng.randrange(1 << 20)) ** 2) for _ in range(5)]
            minv = pow(M, -1, BK)
            rinv = pow(BK, -1, M)
            for T in Ts:
                for kind in ((2, 4) if k % 4 == 0 else (2,)):
                    Cc, H, X = wb.redc(kind, M, inv4, T, k)
                    Q = (-T * minv) % BK
                    V = T + Q * M
                    S = V // BK
                    want = S if S < BK else S - M
                    if V % BK or S != H + Cc or X != want or X >= BK or (X - T * rinv) % M:
                        fail("redc-ext", kind, k, M, T, X, want)
                    if S == BK + M - 1:
                        hit_max += 1
                    cnt += 1
    print("SECTION redc_extremes: checks=%d bound_S=B^k+M-1_attained=%d failures=%d" % (cnt, hit_max, len(FAILS)),
          flush=True)


def sec_sqr_extremes(rng):
    """sqr_fast on all-ones, single-bit, alternating and random values of every k."""
    cnt = 0
    for k in KS:
        BK = 1 << (64 * k)
        xs = [0, 1, BK - 1, BK - 2, BK // 2, BK // 2 - 1, (BK - 1) // 3, 2 * ((BK - 1) // 3),
              int("10" * (32 * k), 2)]
        xs += [(1 << j) for j in range(0, 64 * k, 5)]
        xs += [BK - 1 - (1 << j) for j in range(0, 64 * k, 7)]
        xs += [rng.randrange(BK) for _ in range(200)]
        xs += [int("".join(rng.choice(["0" * 64, "1" * 64]) for _ in range(k)), 2) for _ in range(100)]
        for x in xs:
            if wb.sqr(x, k) != x * x:
                fail("sqr-ext", k, x)
            cnt += 1
    print("SECTION sqr_extremes: checks=%d failures=%d" % (cnt, len(FAILS)), flush=True)


SMALL_PRIMES = [3, 5, 7, 11, 13, 65537, 2147483647, 4294967291, 18446744073709551557]


def sec_prime_powers(rng):
    """N = p^j (and 3^a * 5^b mixes) with 2..16 limbs: results 0 mod N for b a multiple of p,
    scaled moduli with a final reduction mod N, b sharing a factor with N."""
    cnt = 0
    for k in KS:
        lo, hi = 1 << (64 * (k - 1)), 1 << (64 * k)
        for p in SMALL_PRIMES:
            # the powers of p in [B^(k-1), B^k)
            j = 1
            v = p
            while v < lo:
                v *= p
                j += 1
            ns = []
            while v < hi:
                ns.append((v, j))
                v *= p
                j += 1
            for n, j in ns[:2] + ns[-1:]:
                cases = []
                for b in {p, 2 * p if 2 * p < B else p, p * p if p * p < B else p, (B - 1) // p * p, p + 1, 2, B - 1}:
                    for el in ([1], [2], [j - 1], [j], [j + 1], [B - 1], [rng.getrandbits(64) | 1],
                               wb.int_to_limbs(n - 1)):
                        cases.append((b, el))
                cnt += check_pow_both(n, k, cases, "primepow")
        # composite with many small factors
        n = 1
        while n.bit_length() <= 64 * (k - 1):
            n *= rng.choice([3, 5, 7, 11, 13, 17, 19, 23])
        if n.bit_length() <= 64 * k:
            cases = [(b, el) for b in (3, 15, 105, 2642245, 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23, B - 1)
                     for el in ([1], [64], [B - 1], wb.int_to_limbs(n - 1))]
            cnt += check_pow_both(n | 1, k, cases, "smoothN")
    print("SECTION prime_powers: checks=%d failures=%d" % (cnt, len(FAILS)), flush=True)


def sec_trivial(rng):
    """b = 0, b = 1, e = 1 (with and without leading zero limbs) on every k and class."""
    cnt = 0
    for k in KS:
        for cls in CLASSES:
            n = gen_mod(rng, k, cls)
            cases = []
            for b in (0, 1, 2, 3, B - 1):
                for el in ([1], [1, 0], [1, 0, 0, 0], [2], [B - 1, 0], [0, 1]):
                    cases.append((b, el))
            cnt += check_pow_both(n, k, cases, "trivial")
    print("SECTION trivial: checks=%d failures=%d" % (cnt, len(FAILS)), flush=True)


SECTIONS = {
    "modulus": sec_modulus,
    "scale_math": sec_scale_math,
    "band_edge": sec_band_edge,
    "window_exhaustive": sec_window_exhaustive,
    "thresholds": sec_thresholds,
    "exponents": sec_exponents,
    "mul1_adversarial": sec_mul1_adversarial,
    "redc_extremes": sec_redc_extremes,
    "sqr_extremes": sec_sqr_extremes,
    "prime_powers": sec_prime_powers,
    "trivial": sec_trivial,
}


def main():
    names = sys.argv[1:] or list(SECTIONS)
    seed = int(os.environ.get("SEED", "20261127"))
    print("libs:", wb.LIB_PATH, BB_PATH, "seed", seed, flush=True)
    for nm in names:
        t0 = time.time()
        SECTIONS[nm](random.Random(seed ^ zlib.crc32(nm.encode())))
        print("  (%s: %.0f s)" % (nm, time.time() - t0), flush=True)
    print("TOTAL failures=%d" % len(FAILS), flush=True)
    sys.exit(1 if FAILS else 0)


if __name__ == "__main__":
    main()
