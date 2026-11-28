"""Bulk limb-level check of one small-regime routine against the Python-integer model.

usage: python3 check_batch.py ROUTINE K TOTAL SEED [CHUNK]
ROUTINE in sqr, redc2, redc4, mul1n, mul1s, pow
Prints one JSON line with counters; any failure is printed in hex and the run exits with code 1.
"""
import ctypes as C
import json
import struct
import sys
import time

import model
import wb

R = {"sqr": 1, "redc2": 2, "redc4": 3, "mul1n": 4, "mul1s": 5, "pow": 6}
TAG_MOD = 0x4D4F44424C4B0001
B = 1 << 64

fb = int.from_bytes


def main():
    rname, k, total, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    chunk = int(sys.argv[5]) if len(sys.argv) > 5 else 50000
    routine = R[rname]
    L = 8 * k
    BK = 1 << (64 * k)
    MASK = BK - 1
    cap = chunk * (8 * k + 40) + 4096
    buf = (C.c_uint64 * cap)()
    mvall = memoryview(buf).cast("B")
    done = 0
    nmod = 0
    fails = []
    stats = {"calls": 0, "moduli": 0}
    ms = model.Mul1Stats()
    redc_cy = 0
    redc_min_gap = None  # min of (B^k + M - 1) - S over all calls; must stay >= 0
    pow_modes = [0, 0, 0]
    t0 = time.time()
    ci = 0
    while done < total:
        cnt = min(chunk, total - done)
        nw = wb.lib.wb_batch(routine, k, cnt, seed * 1000003 + ci, buf, cap)
        ci += 1
        mv = mvall[: 8 * nw]
        o = 0
        end = 8 * nw
        while o < end:
            hdr = struct.unpack_from("<10Q", mv, o)
            if hdr[0] != TAG_MOD or hdr[1] != k:
                raise SystemExit("bad block header at %d" % o)
            o += 80
            n = fb(mv[o:o + L], "little"); o += L
            M = fb(mv[o:o + L], "little"); o += L
            Rm = fb(mv[o:o + L], "little"); o += L
            ncalls = struct.unpack_from("<Q", mv, o)[0]; o += 8
            f = dict(scaled=hdr[2], shift1=hdr[3], d1=hdr[4], v1=hdr[5], inv4=list(hdr[6:10]), M=M, R=Rm)
            errs = model.check_modulus(n, k, f)
            nmod += 1
            if errs:
                fails.append(("modulus", hex(n), errs))
            shift1 = hdr[3]
            d1, v1 = hdr[4], hdr[5]
            if routine == 1:
                for _ in range(ncalls):
                    x = fb(mv[o:o + L], "little")
                    t = fb(mv[o + L:o + 3 * L], "little")
                    o += 3 * L
                    if x * x != t:
                        fails.append(("sqr", hex(x), hex(t)))
            elif routine in (2, 3):
                negminv = (-pow(M, -1, BK)) & MASK
                lim = BK + M
                for _ in range(ncalls):
                    T = fb(mv[o:o + 2 * L], "little")
                    Cc = fb(mv[o + 2 * L:o + 3 * L], "little")
                    H = fb(mv[o + 3 * L:o + 4 * L], "little")
                    X = fb(mv[o + 4 * L:o + 5 * L], "little")
                    o += 5 * L
                    Q = ((T & MASK) * negminv) & MASK
                    V = T + Q * M
                    S = V >> (64 * k)
                    if (V & MASK) or S != H + Cc or S >= lim:
                        fails.append(("redc-core", hex(M), hex(T), hex(Cc), hex(H)))
                        continue
                    gap = lim - 1 - S
                    if redc_min_gap is None or gap < redc_min_gap:
                        redc_min_gap = gap
                    if S >= BK:
                        redc_cy += 1
                        want = S - M
                    else:
                        want = S
                    if X != want:
                        fails.append(("redc-finish", hex(M), hex(T), hex(X), hex(want)))
            elif routine in (4, 5):
                for _ in range(ncalls):
                    b = struct.unpack_from("<Q", mv, o)[0]
                    xin = fb(mv[o + 8:o + 8 + L], "little")
                    xout = fb(mv[o + 8 + L:o + 8 + 2 * L], "little")
                    o += 8 + 2 * L
                    want, err = model.mul1_model(xin, b, M, k, shift1, d1, v1, ms)
                    if err or xout != want or not model.mul1_spec_ok(xin, b, xout, M, k):
                        fails.append(("mul1", "shift1=%d" % shift1, hex(M), hex(b), hex(xin), hex(xout),
                                      None if want is None else hex(want), err))
            else:
                for _ in range(ncalls):
                    mode, b, el = struct.unpack_from("<3Q", mv, o)
                    o += 24
                    e = fb(mv[o:o + 8 * el], "little"); o += 8 * el
                    out = fb(mv[o:o + L], "little"); o += L
                    pow_modes[mode] += 1
                    want = pow(b, e, n if mode == 2 else M)
                    if out != want:
                        fails.append(("pow", mode, hex(n), hex(M), hex(b), hex(e), hex(out), hex(want)))
            stats["calls"] += ncalls
            if len(fails) >= 20:
                break
        done += cnt
        if fails:
            break
    stats["moduli"] = nmod
    stats["routine"] = rname
    stats["k"] = k
    stats["seed"] = seed
    stats["seconds"] = round(time.time() - t0, 1)
    if routine in (2, 3):
        stats["redc_cy"] = redc_cy
        stats["redc_min_gap_to_BkplusM"] = redc_min_gap
    if routine in (4, 5):
        stats["mul1"] = ms.as_dict()
    if routine == 6:
        stats["pow_modes_bin_win_api"] = pow_modes
    stats["failures"] = len(fails)
    print(json.dumps(stats), flush=True)
    for fl in fails[:20]:
        print("FAIL", fl, flush=True)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
