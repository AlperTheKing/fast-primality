#!/usr/bin/env python3
"""Independent audit of what a4v2 prints with -v for every prime of inputs/primes_*.txt:

 1. the anchors it says it used are admissible for this n: q^(kap+gap) divides n-1 (scalar
    side) or n+1 (torus side), levels within the caps (2^16 for q = 2, 2^20 otherwise), an anchor
    of partial order only when the full power q^v is within the cap, 2 on the torus side only for
    n = 3 mod 4;
 2. dm, dp and the ring credit D are the products that PROOF.md (step 4) and PROOF-v2.md
    (Sections 5-7) define from those anchors (2^(s+1) with +J2; learnt prime in dm only);
 3. the doubled 2-part (+J2) and the learning step (+L) are used only under their conditions;
 4. the printed exponent equals the formula of the Theorem recomputed here from
    (bits, D, R, d, r) -- with the minimum of Section 7 when learning was planned -- and is >= k;
 5. a, c, t are the parameters of step 2; bits is the bit length of n;
 6. fallback lines: exponent = 2*rounds (Miller-Rabin) or floor(t*log2(331776) - 4) (SQFT3).

usage: check_plans.py      env JOBS (default 4).  Writes logs/plans_check.log.
"""
import collections
import math
import os
import re
import subprocess
import sys
from multiprocessing import Pool

import run_primes as RP
from pf_common import a4_params, val

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "a4v2")
DF_ROW = [(2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5), (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15)]
FIELD = re.compile(r" (\w+)=(\S+)")


def cert(bits, D, R, d, r, cache={}):
    key = (bits, D, R, d, r)
    if key in cache:
        return cache[key]
    best = None
    for Om, om, two, num, den in DF_ROW:
        x = D ** (R * (om - 1)) * d ** (r * (Om - 1))
        df = max(0, (num * (bits - 1)) // den - two)
        e = R * df + x.bit_length() - 1
        best = e if best is None or e < best else best
    e5 = (D ** (4 * R) * d ** (4 * r)).bit_length() - 1
    best = min(best, e5)
    if len(cache) < 200000:
        cache[key] = best
    return best


def parse_side(s):
    parts = s.split("+")
    items = []
    if parts[0] != "-":
        for it in parts[0].split("."):
            m = re.fullmatch(r"(\d+)\^(\d+)(?:~(\d+))?", it)
            items.append((int(m.group(1)), int(m.group(2)), int(m.group(3) or 0)))
    j2 = "J2" in parts[1:]
    learn = None
    for p in parts[1:]:
        m = re.fullmatch(r"L(\d+)\.(\d)", p)
        if m:
            learn = (int(m.group(1)), int(m.group(2)))
    return items, j2, learn


def audit(n, k, line, params):
    """list of complaints about one output line (empty if consistent)."""
    bad = []
    if line.startswith("prime"):
        return bad, "trial"
    if not line.startswith("probable-prime"):
        return ["verdict: " + line[:60]], "wrong"
    f = dict(FIELD.findall(line))
    m = RP.EXP_RE.search(line)
    e_print = int(m.group(1))
    if e_print < k:
        bad.append("exponent %d below k" % e_print)
    bits, R, r = int(f["bits"]), int(f["ring"]), int(f["scalar"])
    if bits != n.bit_length():
        bad.append("bits")
    if f["fallback"] == "1":
        why = line.split("why=")[1]
        if why.startswith("sqft3"):
            if e_print != math.floor(R * math.log2(331776.0) - 4.0):
                bad.append("sqft3 exponent")
        elif e_print != 2 * r:
            bad.append("miller-rabin exponent")
        return bad, "fallback"
    a, c, t = params
    if int(f["a"]) != a or int(f["c"]) != c:
        bad.append("a or c differs from the model: %s %s vs %d %d" % (f["a"], f["c"], a, c))
    if int(f["t"]) not in (0, t):
        bad.append("t differs from the model")
    sa, j2, learn = parse_side(f["sa"])
    ta, _, _ = parse_side(f["ta"])
    dm, dp, D = int(f["dm"]), int(f["dp"]), int(f["D"])
    d_model = 1
    odd = 1
    two_s = two_t = None
    for q, kap, gap in sa:
        v = val(n - 1, q)
        cap = 1 << (16 if q == 2 else 20)
        if kap < 1 or q ** kap > cap and kap > 1 or kap + gap > v:
            bad.append("scalar anchor %d^%d~%d not admissible (v=%d)" % (q, kap, gap, v))
        if gap and (kap + gap != v or q ** v > cap or q == 2):
            bad.append("partial scalar anchor %d^%d~%d outside its conditions (v=%d)" % (q, kap, gap, v))
        d_model *= q ** kap
        if q == 2:
            two_s = kap
        else:
            odd *= q ** kap
    dp_model = 1
    for q, kap, gap in ta:
        v = val(n + 1, q)
        cap = 1 << (16 if q == 2 else 20)
        if kap < 1 or q ** kap > cap and kap > 1 or kap + gap > v:
            bad.append("torus anchor %d^%d~%d not admissible (v=%d)" % (q, kap, gap, v))
        if gap and (kap + gap != v or q ** v > cap or q == 2):
            bad.append("partial torus anchor %d^%d~%d outside its conditions (v=%d)" % (q, kap, gap, v))
        dp_model *= q ** kap
        if q == 2:
            two_t = kap
            if n % 4 != 3:
                bad.append("2 on the torus side for n = 1 mod 4")
        else:
            odd *= q ** kap
    if two_s is None:
        bad.append("no scalar anchor at 2")
        return bad, "anchored"
    if len(set(q for q, _, _ in sa)) != len(sa) or len(set(q for q, _, _ in ta)) != len(ta):
        bad.append("repeated prime in an anchor list")
    kstar = two_t if two_t is not None else two_s
    if n % 4 == 3 and ta and two_t is None:
        bad.append("torus anchors in use for n = 3 mod 4 without the torus 2-anchor")
    if j2:
        if n % 4 != 1 or ta or two_s != val(n - 1, 2) or two_s > 16 or a != c or f["chain"] == "ring" or learn:
            bad.append("+J2 outside its conditions")
        kstar += 1
    if D != odd * 2 ** kstar:
        bad.append("ring credit D=%d differs from the model %d" % (D, odd * 2 ** kstar))
    if dp != dp_model:
        bad.append("dp")
    tag = "anchored"
    if learn:
        q, got = learn
        tag = "learning"
        if q > 47 or q == 2 or val(n - 1, q) != 1 or any(x[0] == q for x in sa) or ta or j2 or R < 1:
            bad.append("learning outside its conditions")
        d0 = d_model
        if dm != d0 * (q if got else 1):
            bad.append("dm with learning")
        # r0: least number of scalar rounds for (D, R, d0); r1: least for (D, R, d0 q), at most r0
        if got:
            r1 = r
            r0 = r1
            while cert(bits, D, R, d0, r0) < k and r0 < 60:
                r0 += 1
        else:
            r0 = r
            r1 = r0
            while r1 and cert(bits, D, R, d0 * q, r1 - 1) >= k:
                r1 -= 1
        if r0 < 1 or r1 >= r0 and got and cert(bits, D, R, d0, r1) < k:
            bad.append("learning round counts")
        e_model = min(cert(bits, D, R, d0, r0), cert(bits, D, R, d0 * q, r1))
        if got:
            # the planned r0 is not printed: the least admissible one gives the exponent in all observed cases
            if e_print > cert(bits, D, R, d0 * q, r1):
                bad.append("exponent %d above the bound of the learnt plan" % e_print)
            if e_print != e_model:
                bad.append("exponent %d differs from the model %d (learnt)" % (e_print, e_model))
        elif e_print != e_model:
            bad.append("exponent %d differs from the model %d (learning planned)" % (e_print, e_model))
    else:
        if dm != d_model:
            bad.append("dm=%d differs from the model %d" % (dm, d_model))
        e_model = cert(bits, D, R, dm, r)
        if e_print != e_model:
            bad.append("exponent %d differs from the model %d" % (e_print, e_model))
    if R < 1 or R > 12 or r < 0 or r > 40:
        bad.append("round counts out of range")
    return bad, tag


ROWS = None
PARAMS = {}


def work(job):
    cls, flags = job
    items = ROWS[cls]
    data = "".join("%d\n" % n for _, n in items)
    p = subprocess.run([BIN, "-v"] + flags, input=data, capture_output=True, text=True)
    lines = p.stdout.split("\n")[:-1]
    k = int(flags[1])
    out, tags = [], collections.Counter()
    if len(lines) != len(items) or p.returncode:
        out.append(("PROCESS", cls, flags, p.returncode, len(lines)))
    for (tag, n), line in zip(items, lines):
        bad, kind = audit(n, k, line, PARAMS[n])
        tags[kind] += 1
        for b in bad:
            out.append((tag, n, " ".join(flags), b, line[:260]))
    return out, tags


def setup():
    global ROWS
    rows = [(t, n) for t, n in RP.load()]
    ROWS = {"small": [x for x in rows if x[1].bit_length() < 200],
            "large": [x for x in rows if 200 <= x[1].bit_length() <= 5000],
            "giant": [x for x in rows if x[1].bit_length() > 5000]}
    for _, n in rows:
        if n not in PARAMS:
            PARAMS[n] = a4_params(n)


def main():
    todo = []
    for s in RP.SETS:
        for k in (20, 128, 256):
            for cls in ("small", "large"):
                todo.append((cls, ["-k", str(k)] + s))
        todo.append(("small", ["-k", "64", "--no-trial", "-B", "64"] + s))
        todo.append(("small", ["-k", "128", "--seeded", "--no-trial", "-B", "2048"] + s))
        todo.append(("large", ["-k", "128", "--seeded"] + s))
        todo.append(("giant", ["-k", "128"] + s))
    for s in RP.EXTRA:
        todo.append(("small", ["-k", "128"] + s))
        todo.append(("large", ["-k", "128"] + s))
    bad, tags = [], collections.Counter()
    with Pool(int(os.environ.get("JOBS", "4")), initializer=setup) as pool:
        for out, tg in pool.imap_unordered(work, todo):
            bad += out
            tags.update(tg)
    text = ["plans audited: %d option runs, %d lines: %s" % (len(todo), sum(tags.values()), dict(tags)),
            "inconsistencies: %d" % len(bad)]
    kinds = collections.Counter(re.sub(r"\d+", "#", b[3]) if len(b) == 5 else "process" for b in bad)
    text += ["  %6d  %s" % (c, kk) for kk, c in kinds.most_common()]
    text += ["  " + repr(b) for b in bad[:60]]
    text = "\n".join(text) + "\n"
    open(os.path.join(HERE, "logs", "plans_check.log"), "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
