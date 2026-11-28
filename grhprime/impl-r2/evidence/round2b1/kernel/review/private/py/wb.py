"""ctypes bindings to the white-box build (libwbk) and integer <-> limb helpers.

The library path is taken from the environment variable WB_LIB (default: the release build).
"""
import ctypes as C
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_LIB = os.path.join(HERE, "..", "wb", "target", "release", "libwbk.dylib")
LIB_PATH = os.environ.get("WB_LIB", DEFAULT_LIB)
lib = C.CDLL(LIB_PATH)

U64 = C.c_uint64
P = C.POINTER(U64)
SZ = C.c_size_t

lib.wb_modulus.argtypes = [SZ, P, P]
lib.wb_neg_modinv_4.argtypes = [SZ, P, P]
lib.wb_sqr.argtypes = [SZ, P, P]
lib.wb_redc.argtypes = [C.c_uint32, SZ, P, P, P, P]
lib.wb_mul1.argtypes = [C.c_uint32, SZ, P, U64, P, U64, U64, U64]
lib.wb_kernel.argtypes = [C.c_uint32, C.c_uint32, SZ, P, P, P, U64, U64, U64, P, SZ, P]
lib.wb_pow_limb.argtypes = [SZ, P, U64, P, SZ, P]
lib.wb_mod_new.argtypes = [SZ, P]
lib.wb_mod_new.restype = C.c_void_p
lib.wb_mod_free.argtypes = [C.c_void_p]
lib.wb_mod_pow.argtypes = [C.c_void_p, U64, P, SZ, P]
lib.wb_window.argtypes = [U64, P]
lib.wb_exp_bit_len.argtypes = [P, SZ]
lib.wb_exp_bit_len.restype = U64
lib.wb_get_bit.argtypes = [P, SZ, SZ]
lib.wb_get_bit.restype = U64
lib.wb_batch.argtypes = [C.c_uint32, SZ, U64, U64, P, SZ]
lib.wb_batch.restype = U64

B = 1 << 64
MASK64 = B - 1


def limbs(v, k):
    """int -> ctypes u64 array of exactly k limbs (v must fit)."""
    assert 0 <= v < (1 << (64 * k)), (hex(v), k)
    a = (U64 * k)()
    for i in range(k):
        a[i] = (v >> (64 * i)) & MASK64
    return a


def val(a, k=None):
    if k is None:
        k = len(a)
    r = 0
    for i in range(k - 1, -1, -1):
        r = (r << 64) | a[i]
    return r


def arr(lst):
    a = (U64 * max(1, len(lst)))()
    for i, w in enumerate(lst):
        a[i] = w
    return a


def modulus(n, k):
    out = (U64 * (8 + 2 * k))()
    lib.wb_modulus(k, limbs(n, k), out)
    return dict(
        scaled=out[0],
        shift1=out[1],
        d1=out[2],
        v1=out[3],
        inv4=[out[4], out[5], out[6], out[7]],
        M=val(out[8:8 + k]),
        R=val(out[8 + k:8 + 2 * k]),
    )


def neg_modinv_4(m, k):
    out = (U64 * 4)()
    lib.wb_neg_modinv_4(k, limbs(m, k), out)
    return val(out, 4)


def sqr(x, k):
    t = (U64 * (2 * k))()
    lib.wb_sqr(k, limbs(x, k), t)
    return val(t)


def redc(kind, M, inv4, T, k):
    """returns (core value list C (low k limbs), H (high k limbs), x after finish)."""
    t = limbs(T, 2 * k)
    x = (U64 * k)()
    lib.wb_redc(kind, k, limbs(M, k), arr(inv4), t, x)
    return val(t[0:k]), val(t[k:2 * k]), val(x)


def mul1(shift1, x, b, M, d1, v1, k):
    xa = limbs(x, k)
    m_hi = M >> (64 * (k - 1))
    lib.wb_mul1(1 if shift1 else 0, k, xa, b, limbs(M, k), d1, v1, m_hi)
    return val(xa)


def kernel(win, f, k, b, e_limbs):
    out = (U64 * k)()
    ea = arr(e_limbs)
    lib.wb_kernel(1 if win else 0, f["shift1"], k, limbs(f["M"], k), limbs(f["R"], k),
                  arr(f["inv4"]), f["d1"], f["v1"], b, ea, len(e_limbs), out)
    return val(out)


def pow_limb(n, k, b, e_limbs):
    out = (U64 * k)()
    lib.wb_pow_limb(k, limbs(n, k), b, arr(e_limbs), len(e_limbs), out)
    return val(out)


class Mod:
    def __init__(self, n, k):
        self.k = k
        self.p = lib.wb_mod_new(k, limbs(n, k))

    def pow(self, b, e_limbs, poison=True):
        out = (U64 * self.k)()
        if poison:
            for i in range(self.k):
                out[i] = 0xDEADBEEFDEADBEEF
        lib.wb_mod_pow(self.p, b, arr(e_limbs), len(e_limbs), out)
        return val(out)

    def __del__(self):
        if getattr(self, "p", None):
            lib.wb_mod_free(self.p)
            self.p = None


def window(b):
    out = (U64 * 33)()
    lib.wb_window(b, out)
    return out[0], list(out[1:33])


def exp_bit_len(e_limbs):
    return lib.wb_exp_bit_len(arr(e_limbs), len(e_limbs))


def get_bit(e_limbs, idx):
    return lib.wb_get_bit(arr(e_limbs), len(e_limbs), idx)


def int_to_limbs(v, n=None):
    out = []
    while v:
        out.append(v & MASK64)
        v >>= 64
    if n is not None:
        out += [0] * (n - len(out))
    return out or [0]
