#!/usr/bin/env python3
"""Reduced option matrix on the ASan+UBSan build (a4v2-san, from src/a4v2_abs.c = the snapshot with
an absolute include path): all primes up to 1300 bits and all composites of inputs/.
Any sanitizer report stops the process (non-zero status); it is recorded with the input.
Writes logs/sanitizer_run.log."""
import collections, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import run_primes as RP

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "a4v2-san")
RP.BIN = BIN
env = dict(os.environ, UBSAN_OPTIONS="print_stacktrace=1:halt_on_error=1", ASAN_OPTIONS="detect_stack_use_after_return=1")


def run(flags, numbers):
    lines, crashes, start = [], [], 0
    while start < len(numbers):
        data = "".join("%d\n" % n for n in numbers[start:])
        p = subprocess.run([BIN, "-v"] + flags, input=data, capture_output=True, text=True, env=env)
        got = p.stdout.split("\n")
        if got and got[-1] == "":
            got.pop()
        lines += got
        if len(got) == len(numbers) - start and p.returncode == 0 and not p.stderr.strip():
            break
        if len(got) == len(numbers) - start:
            crashes.append((flags, None, p.returncode, p.stderr[:1500]))
            break
        crashes.append((flags, numbers[start + len(got)], p.returncode, p.stderr[:1500]))
        lines.append("CRASH")
        start = len(lines)
    return lines, crashes


def main():
    primes = [(t, n) for t, n in RP.load() if n.bit_length() <= 1300]
    comps = []
    for line in open(os.path.join(HERE, "inputs", "composites.txt")):
        t, n = line.rstrip("\n").rsplit(" ", 1)
        comps.append((t, int(n)))
    psmall = [x for x in primes if x[1].bit_length() < 200]
    plarge = [x for x in primes if x[1].bit_length() >= 200]
    todo = []
    for s in RP.SETS:
        for k in (64, 256):
            for t in RP.TRIAL[:2]:
                todo.append(("P", psmall, ["-k", str(k)] + s + t))
        todo.append(("P", psmall, ["-k", "20", "--no-trial", "-B", "2048", "--seeded"] + s))
        todo.append(("P", plarge, ["-k", "128"] + s))
        todo.append(("C", comps, ["-k", "128"] + s))
        todo.append(("C", comps, ["-k", "20", "--no-trial", "-B", "64"] + s))
    for s in RP.EXTRA:
        todo.append(("P", psmall, ["-k", "128"] + s))
        todo.append(("P", plarge, ["-k", "128"] + s))
        todo.append(("C", comps, ["-k", "64", "--no-trial"] + s))
    t0 = time.time()
    bad, crashes, dec = [], [], collections.Counter()

    def work(job):
        kind, items, flags = job
        return job, run(flags, [n for _, n in items])

    with ThreadPoolExecutor(max_workers=int(os.environ.get("JOBS", "4"))) as ex:
        for (kind, items, flags), (lines, cr) in ex.map(work, todo):
            crashes += cr
            k = int(flags[1])
            for (tag, n), line in zip(items, lines):
                dec[kind] += 1
                if line == "CRASH":
                    continue
                if kind == "P":
                    ok = line.startswith("prime")
                    if line.startswith("probable-prime"):
                        m = RP.EXP_RE.search(line)
                        ok = bool(m) and int(m.group(1)) >= k
                    if not ok:
                        bad.append((tag, n, flags, line[:200]))
                elif not line.startswith("composite"):
                    bad.append((tag, n, flags, line[:200]))
    out = ["binary: %s (ASan + UBSan, -O1)" % BIN,
           "primes up to 1300 bits: %d (%d below 200 bits), composites: %d" % (len(primes), len(psmall), len(comps)),
           "option runs: %d, decisions: %s, wall %.1fs" % (len(todo), dict(dec), time.time() - t0),
           "wrong answers: %d" % len(bad)] + ["  " + repr(b) for b in bad[:50]]
    out += ["sanitizer reports / abnormal exits: %d" % len(crashes)]
    for flags, n, rc, err in crashes[:10]:
        out += ["  flags=%s input=%s status=%s" % (" ".join(flags), n, rc), "  " + err.replace("\n", "\n  ")]
    text = "\n".join(out) + "\n"
    open(os.path.join(HERE, "logs", "sanitizer_run.log"), "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
