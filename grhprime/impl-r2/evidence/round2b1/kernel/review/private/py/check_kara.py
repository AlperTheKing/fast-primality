#!/usr/bin/env python3
"""Check the one-level Karatsuba squaring against Python integers.

stdin: binary stream from `harness_wb kara SEED COUNT`: for each size a header
(u32 n, u64 count) followed by count records of n limbs x and 2n limbs t (little endian);
t was poisoned before the call, so every limb must have been written.
Checks t == x*x and reports how often the special half patterns occurred.
"""
import struct
import sys

f = sys.stdin.buffer
fails = 0
grand = 0
while True:
    hdr = f.read(12)
    if not hdr:
        break
    n, cnt = struct.unpack("<IQ", hdr)
    h = n // 2
    HB = 64 * h
    maskh = (1 << HB) - 1
    ones = maskh
    rec = 8 * 3 * n
    xs = 8 * n
    pat = {"lo==hi": 0, "|lo-hi|==1": 0, "lo==0 or hi==0": 0, "lo or hi all ones": 0, "x==0": 0, "x==B^n-1": 0}
    left = cnt
    while left:
        batch = min(left, 8192)
        data = f.read(rec * batch)
        if len(data) != rec * batch:
            print("SHORT READ", n, len(data), rec * batch)
            sys.exit(2)
        mv = memoryview(data)
        for i in range(batch):
            o = i * rec
            x = int.from_bytes(mv[o:o + xs], "little")
            t = int.from_bytes(mv[o + xs:o + rec], "little")
            if x * x != t:
                fails += 1
                if fails <= 10:
                    print("FAIL n=%d x=%#x" % (n, x), flush=True)
            lo = x & maskh
            hi = x >> HB
            if lo == hi:
                pat["lo==hi"] += 1
            elif lo - hi in (1, -1):
                pat["|lo-hi|==1"] += 1
            if lo == 0 or hi == 0:
                pat["lo==0 or hi==0"] += 1
            if lo == ones or hi == ones:
                pat["lo or hi all ones"] += 1
            if x == 0:
                pat["x==0"] += 1
            if x == (1 << (64 * n)) - 1:
                pat["x==B^n-1"] += 1
        left -= batch
    grand += cnt
    print("n=%d checked=%d" % (n, cnt), " ".join("%s:%d" % kv for kv in pat.items()), flush=True)
print("TOTAL", grand, "FAILURES", fails)
sys.exit(1 if fails else 0)
