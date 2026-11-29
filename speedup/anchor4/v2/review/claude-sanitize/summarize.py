#!/usr/bin/env python3
"""Reads logs/manifest_<group>.tsv and the job outputs; prints, per group,
  - jobs, decisions, return codes that are not the expected ones, signals
  - sanitizer reports (ASan, UBSan), shim reports, contract failures, malloc/GuardMalloc messages
  - differential result: for every key, the normalised stdout of each build against the plain build
  - verdicts against an independent Miller-Rabin (primes accepted, composites rejected)
  - which refinements of version 2 were reached (from the verbose lines of the plain build)
usage: summarize.py GROUP...
"""
import collections, os, random, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
rnd = random.Random(7)


def is_prime(n, rounds=24):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = rnd.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


PRIME_CACHE = {}


def expected(name):
    if name not in PRIME_CACHE:
        path = os.path.join(HERE, "in", name + ".txt")
        nums = [int(x) for x in open(path).read().split()]
        if name.startswith("holdout"):
            PRIME_CACHE[name] = [True] * len(nums)  # the primes of ../../../data: taken as given, not re-tested here
        elif name == "constructed":
            PRIME_CACHE[name] = [False] * len(nums)  # composite by construction (../../../review/composites)
        else:
            PRIME_CACHE[name] = [is_prime(x, 6) for x in nums]
    return PRIME_CACHE[name]


def norm(text):
    return re.sub(r"time_ns=\d+", "time_ns=*", text)


FIND = re.compile(r"ERROR: AddressSanitizer|runtime error:|MPN-SHIM (BOUNDS|OVERLAP|SIZE|EXACT|CONTRACT)|malloc: \*\*\*|"
                  r"GuardMalloc\[[^]]*\]: (?!Allocations|version| - )|Segmentation|Bus error|pool exhausted|fatal:")
SUMM = re.compile(r"MPN-SHIM summary: checked_calls=(\d+) contract_failures=(\d+)")
UB = re.compile(r"([^\s:]+:\d+:\d+): runtime error: (.*)")


def main():
    for g in sys.argv[1:]:
        rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(HERE, "logs", "manifest_%s.tsv" % g))]
        d = os.path.join(HERE, "logs", "runs", g)
        bykey = collections.defaultdict(dict)
        per_build = collections.Counter()
        bad_rc, findings, ubsites = [], [], collections.Counter()
        shim_calls = shim_fail = 0
        decisions = 0
        secs = 0.0
        for idx, build, key, rc, sec, cmd in rows:
            out = open(os.path.join(d, idx + ".out"), errors="replace").read()
            err = open(os.path.join(d, idx + ".err"), errors="replace").read()
            rc = int(rc)
            secs += float(sec)
            per_build[build] += 1
            decisions += out.count("\n")
            bykey[key][build] = (idx, out, rc)
            if rc != 0 and g != "g9":
                bad_rc.append((idx, build, key, rc))
            for m in SUMM.finditer(err):
                shim_calls += int(m.group(1))
                shim_fail += int(m.group(2))
            for line in err.splitlines():
                u = UB.search(line)
                if u:
                    loc = u.group(1).replace("../../../../../grhprime/notes/frobenius/", "")
                    kind = re.sub(r"-?\d+", "N", u.group(2))
                    ubsites[(build if build == "int" else "NOT-int:" + build, loc, kind)] += 1
                    if build != "int":
                        findings.append((idx, build, key, line[:200]))
                elif FIND.search(line):
                    findings.append((idx, build, key, line[:200]))
        print("== %s: %d jobs, %d output lines, sum of job times %.1f s" % (g, len(rows), decisions, secs))
        print("   jobs per build: " + ", ".join("%s %d" % kv for kv in sorted(per_build.items())))
        print("   unexpected return codes: %d %s" % (len(bad_rc), bad_rc[:8]))
        print("   sanitizer/shim/malloc findings outside the integer build: %d" % len(findings))
        for f in findings[:12]:
            print("      ", f)
        print("   shim: checked mpn calls %d, contract failures %d" % (shim_calls, shim_fail))
        if ubsites:
            print("   UBSan sites (build, location, kind): ")
            for (b, loc, kind), cnt in sorted(ubsites.items()):
                print("      %-8s %-28s x%-4d %s" % (b, loc, cnt, kind[:110]))
        # differential
        compared = differ = noref = 0
        for key, builds in sorted(bykey.items()):
            if "plain" not in builds:
                noref += 1
                continue
            ref = norm(builds["plain"][1])
            for b, (idx, out, rc) in builds.items():
                if b == "plain":
                    continue
                compared += 1
                if norm(out) != ref or rc != builds["plain"][2]:
                    differ += 1
                    if differ <= 10:
                        print("      DIFF key=[%s] build=%s job=%s (plain job %s)" % (key, b, idx, builds["plain"][0]))
        print("   differential: %d outputs compared with the plain build of the same key, %d differ (%d keys without a plain run)"
              % (compared, differ, noref))
        # verdicts and coverage, from every build
        wrong = 0
        cov = collections.Counter()
        maxns = maxnt = 0
        for key, builds in bykey.items():
            if "|" not in key or g in ("g5", "g6", "g9"):
                continue
            opts, f = key.split("|")
            name = {"holdout_4096_5": "holdout_4096", "holdout_8192_2": "holdout_8192", "sweep": "small_sweep"}.get(f, f)
            if name == "crlf":
                continue
            exp = expected(name)
            for b, (idx, out, rc) in builds.items():
                lines = out.splitlines()
                if rc == 0 and len(lines) != len(exp) and not f.startswith("holdout_4096_5") and not f.startswith("holdout_8192_2"):
                    print("      LINES key=[%s] build=%s: %d lines for %d inputs" % (key, b, len(lines), len(exp)))
                for i, line in enumerate(lines):
                    cov["verdict lines checked"] += 1
                    says = not line.startswith("composite")
                    if says != exp[i]:
                        wrong += 1
                        if wrong <= 10:
                            print("      VERDICT key=[%s] build=%s input %d: %s" % (key, b, i, line[:160]))
                    if b == "plain":
                        cov["decisions"] += 1
                        m = re.search(r" sa=(\S+) ta=(\S+) ", line)
                        if not m:
                            continue
                        sa, ta = m.group(1), m.group(2)
                        cov["partial scalar anchor (~)"] += "~" in sa
                        cov["partial torus anchor (~)"] += "~" in ta
                        cov["2-part doubled (+J2)"] += "+J2" in sa
                        cov["learning planned (+L)"] += "+L" in sa
                        cov["learning acquired (+Lq.1)"] += bool(re.search(r"\+L\d+\.1", sa))
                        cov["chain=ring"] += " chain=ring " in line
                        cov["chain=scalar+ladder"] += " chain=scalar+ladder " in line
                        cov["chain=scalar+torus"] += " chain=scalar+torus " in line
                        cov["fallback"] += " fallback=1 " in line
                        cov["torus anchors"] += ta != "-"
                        if sa != "-":
                            maxns = max(maxns, sa.split("+")[0].count(".") + 1)
                        if ta != "-":
                            maxnt = max(maxnt, ta.count(".") + 1)
        if cov:
            print("   verdicts against Miller-Rabin: %d wrong" % wrong)
            print("   reached (plain build): " + ", ".join("%s %d" % kv for kv in cov.items()) + ", most anchors %d scalar / %d torus" % (maxns, maxnt))
        if g == "g5":
            c = collections.Counter()
            for key, builds in bykey.items():
                if "plain" not in builds:
                    continue
                for line in builds["plain"][1].splitlines():
                    c["lines"] += 1
                    if " bits=" not in line:
                        c["not counted: " + line.split("verdict=")[1].split(" why=")[0]] += 1
                        continue
                    c["counted"] += 1
                    c["enumerated (units>0)"] += " units=0 " not in line
                    c["learning axis (q>0)"] += " q=0 " not in line
                    c["roots learnt"] += not line.endswith("roots=-")
                    c["overflow=1"] += " overflow=1 " in line
                    c["J2=1"] += " J2=1 " in line
                    c["partial (~)"] += "~" in line
                    c["torus anchors"] += " ta=- " not in line
                    c["ladder=1"] += " ladder=1 " in line
                    c["chain=1"] += " chain=1 " in line
            print("   count mode (plain build): " + ", ".join("%s %d" % kv for kv in sorted(c.items())))
        if g == "g9":
            for key, builds in sorted(bykey.items()):
                print("      %s: " % key + "; ".join("%s rc=%d" % (b, v[2]) for b, v in sorted(builds.items())))


if __name__ == "__main__":
    main()
