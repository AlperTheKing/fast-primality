"""Python-integer model of the small regime (independent of the kernel code).

Two kinds of checks are made for every routine:
  * the mathematical specification (what the caller relies on), and
  * a bit-exact model of the documented algorithm (so that intermediate bounds can be measured).
"""

B = 1 << 64
B2 = B * B
THIRD2 = (B2 - 1) // 3  # 0x5555...5555 (128 bits), exact since 3 | B - 1


def modulus_model(n, k):
    """Expected (scaled, shift1, scale) from SPEC + REPORT section 4.1, by hand."""
    top = n >> (64 * (k - 1))
    if top >> 63:
        return 0, 0, 1
    d2 = n >> (64 * (k - 2))
    c = (B2 - 1) // (d2 + 1)
    if c >= 3:
        return 1, 0, (c if c & 1 else c - 1)
    return 0, 1, 1


def check_modulus(n, k, f):
    """Return list of error strings for the Modulus::new fields f of modulus n (k limbs)."""
    errs = []
    BK = 1 << (64 * k)
    M = f["M"]
    scaled, shift1, scale = modulus_model(n, k)
    if (f["scaled"], f["shift1"]) != (scaled, shift1):
        errs.append("flags %r != model %r" % ((f["scaled"], f["shift1"]), (scaled, shift1)))
    if M != scale * n:
        errs.append("M != scale*N (scale %d)" % scale)
    # invariants the arithmetic relies on
    if not (M & 1) or not (0 < M < BK) or M % n or (M // n) % 2 == 0:
        errs.append("M not an odd multiple of N below B^k")
    m_hi = M >> (64 * (k - 1))
    if f["shift1"]:
        if not (BK // 4 <= M < BK // 2):
            errs.append("shift1 M outside [B^k/4, B^k/2)")
        if not (M >= THIRD2 << (64 * (k - 2))):
            errs.append("shift1 M below (B^2-1)/3 * B^(k-2)")
        norm = (2 * M) >> (64 * (k - 1))
    else:
        if not (M >= BK // 2):
            errs.append("M not normalized")
        norm = m_hi
    if not (1 << 63 <= norm < B):
        errs.append("m_norm_hi out of range")
    d1 = (norm + 1) % B
    v1 = (B2 - 1) // d1 - B if d1 else 0
    if f["d1"] != d1:
        errs.append("d1 %x != %x" % (f["d1"], d1))
    if f["v1"] != v1:
        errs.append("v1 %x != %x" % (f["v1"], v1))
    inv = f["inv4"][0] | (f["inv4"][1] << 64) | (f["inv4"][2] << 128) | (f["inv4"][3] << 192)
    if (M * inv + 1) % (1 << 256):
        errs.append("inv4 is not -M^-1 mod B^4")
    if f["R"] != BK % M:
        errs.append("R != B^k mod M")
    return errs


class Mul1Stats:
    def __init__(self):
        self.calls = 0
        self.cond_sub = 0          # !SHIFT1: x >= M subtraction taken
        self.cond_test = 0         # !SHIFT1: u1 >= m_hi test true
        self.pre_sub = [0] * 8     # SHIFT1: number of pre-subtractions
        self.corr = [0] * 16       # number of final correction subtractions
        self.max_r_over_M = 0.0
        self.min_mulv_headroom = B2  # min of 2^128 - 1 - (u1*v1 + top); must stay >= 0
        self.d1zero = 0
        self.xin_ge_M = 0
        self.qgap = [0] * 16       # floor(P/M) - q

    def merge(self, o):
        for a in ("calls", "cond_sub", "cond_test", "d1zero", "xin_ge_M"):
            setattr(self, a, getattr(self, a) + getattr(o, a))
        for a in ("pre_sub", "corr", "qgap"):
            s, t = getattr(self, a), getattr(o, a)
            for i in range(len(s)):
                s[i] += t[i]
        self.max_r_over_M = max(self.max_r_over_M, o.max_r_over_M)
        self.min_mulv_headroom = min(self.min_mulv_headroom, o.min_mulv_headroom)

    def as_dict(self):
        return {a: getattr(self, a) for a in ("calls", "cond_test", "cond_sub", "d1zero", "xin_ge_M",
                                              "pre_sub", "corr", "qgap", "max_r_over_M",
                                              "min_mulv_headroom")}


def mul1_model(x, b, M, k, shift1, d1, v1, st=None):
    """Bit-exact model of mul1_fixed. Returns (out, error string or None)."""
    BK = 1 << (64 * k)
    sh = 64 * (k - 2)
    m_hi = M >> (64 * (k - 1))
    if st is not None:
        st.calls += 1
        if x >= M:
            st.xin_ge_M += 1
        if d1 == 0:
            st.d1zero += 1
    if not shift1:
        top = (b * (x >> sh)) >> 64
        u1 = top >> 64
        if d1 != 0 and u1 >= m_hi:
            if st is not None:
                st.cond_test += 1
            if x >= M:
                x -= M
                if st is not None:
                    st.cond_sub += 1
                top = (b * (x >> sh)) >> 64
                u1 = top >> 64
    else:
        ns = 0
        while x >= M:
            x -= M
            ns += 1
        if st is not None:
            st.pre_sub[ns] += 1
        top = (2 * b * (x >> sh)) >> 64
        if top >= B2:
            return None, "SHIFT1 top overflows u128"
        u1 = top >> 64
    if d1 == 0:
        q = u1
    else:
        acc = u1 * v1 + top
        if acc >= B2:
            return None, "u1*v1 + top overflows u128 (u1=%x)" % u1
        if st is not None:
            hr = B2 - 1 - acc
            if hr < st.min_mulv_headroom:
                st.min_mulv_headroom = hr
        q = acc >> 64
    if q >= B:
        return None, "q does not fit a limb"
    P = b * x
    r = P - q * M
    if r < 0:
        return None, "q > floor(b*x/M): negative remainder"
    if st is not None:
        g = P // M - q
        st.qgap[min(g, 15)] += 1
        f = r / M
        if f > st.max_r_over_M:
            st.max_r_over_M = f
    c = 0
    while r >= BK:
        r -= M
        c += 1
    if st is not None:
        st.corr[min(c, 15)] += 1
    return r, None


def mul1_spec_ok(xin, b, out, M, k):
    """What the caller relies on: out < B^k and out = b*xin (mod M)."""
    return 0 <= out < (1 << (64 * k)) and (out - b * xin) % M == 0
