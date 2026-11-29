#!/usr/bin/env python3
"""Part 1c: differential test through the program itself.

For every input: target/a4v2 -k K -J -v --seeded N  against the same with --no-ladder.
The verbose line must be identical except chain=scalar+ladder / scalar+torus, the
operation counts (mul, sqr, redc) and the time.

With DUMP=1 the instrumented copy harness/a4v2_dump (a4v2.c plus one fprintf of the
result u of the torus chain, see part1 setup) is run as well: its stdout must equal the
program's (apart from the time), u must be the same with and without the ladder, and u
must equal ((h - 2tX)/d)^m computed here in Python, with m = (n+1)/F+ checked against
the definition of F+ (primes up to the bound of the program that divide n+1).

usage: part1_program_diff.py FILE:LINES [FILE:LINES ...]   (env K="128 256", DUMP=1)
"""
import os
import subprocess
import sys
import time
from math import gcd

from part1_ladder import direct

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "..", "..", "target", "a4v2")
DUMPBIN = os.path.join(HERE, "harness", "a4v2_dump")
VOLATILE = ("chain", "mul", "sqr", "redc", "time_ns")


def parse(line):
    line, _, why = line.partition(" why=")
    tok = line.split() + ["why=" + why.replace(" ", "_")]
    rec = {"verdict": tok[0]}
    extra = []
    for x in tok[1:]:
        if "=" in x:
            k, _, v = x.partition("=")
            rec[k] = v
        else:
            extra.append(x)
    rec["_extra"] = " ".join(extra)
    return rec


def run(binary, opts, n, env=None):
    out = subprocess.run([binary] + opts + [str(n)], capture_output=True, text=True, env=env)
    return out.returncode, out.stdout.strip(), out.stderr.strip()


def small_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\0\0"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    return [i for i in range(limit + 1) if sieve[i]]


PR = small_primes(1 << 20)


def bound_of(bits):  # PROOF.md step 1: B about bits^2/48, between 2^11 and 2^20
    b = bits * bits / 48.0
    return int(min(max(b, 2048), 1048576))


def main():
    ks = [int(x) for x in os.environ.get("K", "128 256").split()]
    dump = os.environ.get("DUMP", "1") == "1"
    inputs = []
    for spec in sys.argv[1:]:
        path, _, cnt = spec.partition(":")
        with open(path) as f:
            rows = [int(x) for x in f.read().split()]
        inputs += [(os.path.basename(path), n) for n in (rows[: int(cnt)] if cnt else rows)]
    t0 = time.time()
    tally, mism = {}, []

    def add(k, v=1):
        tally[k] = tally.get(k, 0) + v

    saved = []
    for name, n in inputs:
        for k in ks:
            base = ["-k", str(k), "-J", "-v", "--seeded"] + os.environ.get("OPTS", "").split()
            rc1, o1, e1 = run(BIN, base, n)
            rc2, o2, e2 = run(BIN, base + ["--no-ladder"], n)
            add("pairs of runs")
            add("pairs of runs[%s, k=%d]" % (name, k))
            if rc1 or rc2 or e1 or e2:
                mism.append(("exit status or stderr", name, k, n, rc1, rc2, e1, e2))
                continue
            a, b = parse(o1), parse(o2)
            add("verdict " + a["verdict"])
            if a["verdict"] == "composite":
                add("  composite, why=" + o1.partition(" why=")[2])
            diff = [key for key in sorted(set(a) | set(b)) if key not in VOLATILE and a.get(key) != b.get(key)]
            if diff:
                mism.append(("plan lines differ in %s" % diff, name, k, n, o1, o2))
            add("chain with ladder: " + a["chain"])
            add("chain without ladder: " + b["chain"])
            if a["chain"] == "scalar+ladder" and b["chain"] == "scalar+torus":
                add("ladder used, compared with the chain in R")
                if a["ta"] != "-":
                    add("  of these with torus anchors in use")
                if "~" in a["ta"]:
                    add("  of these with a torus anchor of partial order")
                if int(a["dlp"]) > 0:
                    add("  of these with a discrete-log count > 0 (equal in both runs)")
                saved.append((int(b["mul"]) - int(a["mul"]), int(a["sqr"]) - int(b["sqr"]), int(b["redc"]) - int(a["redc"]),
                              n.bit_length()))
            elif a["chain"] != b["chain"]:
                mism.append(("unexpected chains", name, k, n, a["chain"], b["chain"]))
            if dump:
                env = dict(os.environ, A4_DUMP_U0="1")
                rc3, o3, e3 = run(DUMPBIN, base, n, env)
                rc4, o4, e4 = run(DUMPBIN, base + ["--no-ladder"], n, env)
                c3, c4 = parse(o3), parse(o4)
                for x, y, err, which in ((a, c3, e3, "ladder"), (b, c4, e4, "no-ladder")):
                    # the dump converts u out of Montgomery form: two more reductions are counted
                    if err and int(y["redc"]) - int(x["redc"]) != 2:
                        mism.append(("instrumented copy: redc differs by other than 2 (%s)" % which, name, k, n))
                    d2 = [key for key in sorted(set(x) | set(y))
                          if key not in ("time_ns", "redc" if err else "") and x.get(key) != y.get(key)]
                    if d2:
                        mism.append(("instrumented copy prints another line (%s): %s" % (which, d2), name, k, n))
                if not e3 and not e4:
                    add("no torus chain run (nothing to dump)")
                    continue
                if not e3.startswith("U0 ") or not e4.startswith("U0 "):
                    mism.append(("dump missing", name, k, n, e3, e4))
                    continue
                r3, r4 = parse(e3), parse(e4)
                add("dumped pairs")
                if (r3["ladder"], r4["ladder"]) != ("1", "0"):
                    mism.append(("dump: ladder flags", name, k, n, r3["ladder"], r4["ladder"]))
                for key in ("n", "c", "t", "m", "e0", "e1"):
                    if r3[key] != r4[key]:
                        mism.append(("dump: %s differs between ladder and chain in R" % key, name, k, n))
                c, t, m = int(r3["c"]), int(r3["t"]), int(r3["m"])
                u = (int(r3["e0"]), int(r3["e1"]))
                ref = direct(n, c, t, m)
                if ref is None or ref[0] != u:
                    mism.append(("dump: u != ((h-2tX)/d)^m in Python", name, k, n))
                else:
                    add("u of the program equals the Python power")
                # m = (n+1)/F+ with F+ = prod q^v over the primes q <= B dividing n+1
                B = bound_of(n.bit_length())
                F = 1
                for q in PR:
                    if q > B:
                        break
                    if q == 2 and n % 4 == 1:
                        continue  # Q+ contains 2 only if n = 3 mod 4 (PROOF.md, step 1)
                    while (n + 1) % (F * q) == 0:
                        F *= q
                if (n + 1) % m or (n + 1) // m != F:
                    mism.append(("dump: m != (n+1)/F+", name, k, n, m, F))
                else:
                    add("exponent m equals (n+1)/F+")
    for key in sorted(tally):
        print("%8d  %s" % (tally[key], key))
    if saved:
        for lo, hi in ((0, 600), (600, 10 ** 9)):
            sel = [x for x in saved if lo <= x[3] < hi]
            if sel:
                print("operation counts, %d inputs of %d..%d bits: the ladder run has on average %.1f fewer general products, "
                      "%.1f more squares, %.1f fewer reductions (per exponent bit: %.3f, %.3f)"
                      % (len(sel), min(x[3] for x in sel), max(x[3] for x in sel), sum(x[0] for x in sel) / len(sel),
                         sum(x[1] for x in sel) / len(sel), sum(x[2] for x in sel) / len(sel),
                         sum(x[0] / x[3] for x in sel) / len(sel), sum(x[1] / x[3] for x in sel) / len(sel)))
    print("mismatches: %d" % len(mism))
    for x in mism[:20]:
        print("  MISMATCH", x)
    print("%.1f s" % (time.time() - t0))
    return 1 if mism else 0


if __name__ == "__main__":
    sys.exit(main())
