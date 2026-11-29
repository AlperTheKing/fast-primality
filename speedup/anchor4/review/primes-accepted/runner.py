"""Run the review binary on lists of proved primes and record every anomaly.

usage: runner.py JOB [binary]
Each run pipes one list through stdin with -v, so that the plan of every decision is kept
when something goes wrong.  An anomaly is: a line that is not "prime"/"probable-prime", a
printed exponent below the requested target, a missing line, a nonzero exit status, or
anything on stderr.
"""
import json
import os
import re
import subprocess
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
LISTS = os.path.join(HERE, "lists")
RES = os.path.join(HERE, "results")
os.makedirs(RES, exist_ok=True)

RE_E = re.compile(r"error<=2\^-(\d+)")
RE_KV = re.compile(r"(\w+)=(\S+)")


def target_of(opts):
    k = 128
    for i, o in enumerate(opts):
        if o == "-k":
            k = int(opts[i + 1])
    return k


DF_ROW = [(2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5), (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15)]


def theorem_exponent(bits, D, R, d, r):
    """e of PROOF.md section 6 from the printed plan (exact integers, floors)"""
    best = None
    for Om, om, two, num, den in DF_ROW:
        x = D ** (R * (om - 1)) * d ** (r * (Om - 1))
        df = max(0, (num * (bits - 1)) // den - two)
        e = R * df + x.bit_length() - 1
        if best is None or e < best:
            best = e
    e5 = (D ** (4 * R) * d ** (4 * r)).bit_length() - 1
    return min(best, e5)


def check_plan(nstr, line, kv, e):
    """consistency of one printed A4 plan with PROOF.md: anchors divide n-1 / n+1, the
    ring credit D follows step 4, and the printed exponent is the theorem's value"""
    n = int(nstr)
    probs = []
    sa = [] if kv["sa"] == "-" else [tuple(map(int, t.split("^"))) for t in kv["sa"].split(".")]
    ta = [] if kv["ta"] == "-" else [tuple(map(int, t.split("^"))) for t in kv["ta"].split(".")]
    dm = dp = 1
    for q, kap in sa:
        if (n - 1) % (q ** kap):
            probs.append("scalar anchor %d^%d does not divide n-1" % (q, kap))
        dm *= q ** kap
    for q, kap in ta:
        if (n + 1) % (q ** kap):
            probs.append("torus anchor %d^%d does not divide n+1" % (q, kap))
        dp *= q ** kap
    D = 1
    two_plus = [kap for q, kap in ta if q == 2]
    two_minus = [kap for q, kap in sa if q == 2]
    for q, kap in sa + ta:
        if q != 2:
            D *= q ** kap
    D *= 2 ** (two_plus[0] if two_plus else two_minus[0] if two_minus else 0)
    trunc = len(kv["dm"]) >= 119 or len(kv["dp"]) >= 119 or len(kv["D"]) >= 159
    if not trunc:
        if int(kv["dm"]) != dm or int(kv["dp"]) != dp:
            probs.append("dm/dp differ from the anchor lists")
        if int(kv["D"]) != D:
            probs.append("ring credit D=%s differs from step 4 of the proof (%d)" % (kv["D"], D))
    R, r = int(kv["ring"]), int(kv["scalar"])
    want = theorem_exponent(int(kv["bits"]), D, R, dm, r)
    if e != want:
        probs.append("printed exponent %d, theorem gives %d" % (e, want))
    return probs, trunc


def run(listname, opts, binary="a4", label=None, numbers=None, expect_prime=True):
    path = os.path.join(LISTS, listname)
    if numbers is None:
        with open(path) as f:
            numbers = [l.strip() for l in f if l.strip()]
    k = target_of(opts)
    t0 = time.time()
    p = subprocess.run([os.path.join(HERE, binary), "-v"] + list(opts), input="\n".join(numbers) + "\n", capture_output=True, text=True)
    dt = time.time() - t0
    lines = p.stdout.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    st = Counter()
    chains = Counter()
    whys = Counter()
    rounds = Counter()
    anomalies = []
    minmargin = None
    maxns = maxnt = 0
    if p.returncode != 0:
        anomalies.append({"type": "exit", "rc": p.returncode})
    if p.stderr.strip():
        anomalies.append({"type": "stderr", "text": p.stderr[:2000]})
    if len(lines) != len(numbers):
        anomalies.append({"type": "linecount", "got": len(lines), "want": len(numbers)})
    for idx, line in enumerate(lines):
        verdict = line.split(" ", 1)[0]
        st[verdict] += 1
        kv = dict(RE_KV.findall(line))
        if verdict == "composite" and expect_prime:
            anomalies.append({"type": "PRIME_REJECTED", "n": numbers[idx] if idx < len(numbers) else "?", "line": line})
            continue
        if verdict not in ("prime", "probable-prime", "composite"):
            anomalies.append({"type": "badline", "n": numbers[idx] if idx < len(numbers) else "?", "line": line[:500]})
            continue
        if verdict == "probable-prime":
            m = RE_E.search(line)
            e = int(m.group(1)) if m else -1
            if e < k:
                anomalies.append({"type": "EXPONENT_BELOW_TARGET", "n": numbers[idx], "line": line})
            mg = e - k
            if minmargin is None or mg < minmargin:
                minmargin = mg
            if kv.get("fallback") == "1":
                whys[kv.get("why", "?").split("(")[0] + line.split("why=")[1][len(kv.get("why", "")):][:40]] += 1
                st["fallback"] += 1
            elif kv.get("why", "").startswith("miller-rabin"):
                st["mr_no_small_nonresidue"] += 1
            else:
                if len(numbers) <= 2500 or idx % 37 == 0:
                    probs, trunc = check_plan(numbers[idx], line, kv, e)
                    st["plans_checked"] += 1
                    if trunc:
                        st["plan_fields_truncated"] += 1
                    for pr in probs:
                        anomalies.append({"type": "PLAN_INCONSISTENT", "n": numbers[idx], "what": pr, "line": line})
                chains[kv.get("chain", "?")] += 1
                rounds[kv.get("ring", "?") + "+" + kv.get("scalar", "?")] += 1
                sa, ta = kv.get("sa", "-"), kv.get("ta", "-")
                ns = 0 if sa == "-" else sa.count(".") + 1
                nt = 0 if ta == "-" else ta.count(".") + 1
                maxns = max(maxns, ns)
                maxnt = max(maxnt, nt)
                if nt:
                    st["with_torus"] += 1
    rec = {
        "list": label or listname,
        "opts": " ".join(opts),
        "binary": binary,
        "inputs": len(numbers),
        "verdicts": dict(st),
        "chains": dict(chains),
        "fallback_why": dict(whys),
        "rounds_top": dict(rounds.most_common(6)),
        "max_anchors": [maxns, maxnt],
        "min_e_minus_k": minmargin,
        "seconds": round(dt, 2),
        "anomalies": len(anomalies),
    }
    with open(os.path.join(RES, "runs.jsonl"), "a") as f:
        f.write(json.dumps(rec) + "\n")
    if anomalies:
        with open(os.path.join(RES, "anomalies.jsonl"), "a") as f:
            for a in anomalies:
                a["list"] = label or listname
                a["opts"] = " ".join(opts)
                a["binary"] = binary
                f.write(json.dumps(a) + "\n")
    return rec, anomalies


def show(rec):
    v = rec["verdicts"]
    print("%-22s %-34s n=%-7d prime=%-6d pp=%-7d comp=%-3d fb=%-6d chains=%s anom=%d %.1fs" % (
        rec["list"][:22], rec["opts"][:34], rec["inputs"], v.get("prime", 0), v.get("probable-prime", 0), v.get("composite", 0),
        v.get("fallback", 0), json.dumps(rec["chains"], separators=(",", ":")), rec["anomalies"], rec["seconds"]), flush=True)


def matrix(listname, modes, ks, bs, extra=(), reps=1, binary="a4", numbers=None, label=None):
    tot = 0
    bad = 0
    for rep in range(reps):
        for mode in modes:
            for k in ks:
                for b in bs:
                    opts = list(extra) + list(mode)
                    if k is not None:
                        opts += ["-k", str(k)]
                    if b is not None:
                        opts += ["-B", str(b)]
                    rec, an = run(listname, opts, binary=binary, numbers=numbers, label=label)
                    show(rec)
                    tot += rec["inputs"]
                    bad += len(an)
    return tot, bad


MODES4 = [[], ["-S"], ["-J"], ["--no-sqft3"]]
KS4 = [20, 64, 128, 256]
BS4 = [None, 64, 4096, 1000000]

def load_group(prefix, lo, hi):
    """primes of all lists whose name starts with prefix, with lo <= bits <= hi"""
    import glob
    out = []
    for path in sorted(glob.glob(os.path.join(LISTS, prefix + "*.txt"))):
        if os.path.basename(path) == "c_extreme.txt" and hi < 6000:
            continue
        for l in open(path):
            l = l.strip()
            if l and lo <= int(l).bit_length() <= hi:
                out.append(l)
    return sorted(set(out), key=int)


MODE_BY_NAME = {"def": [], "S": ["-S"], "J": ["-J"], "nosq": ["--no-sqft3"], "Snosq": ["-S", "--no-sqft3"], "Jnosq": ["-J", "--no-sqft3"]}

if __name__ == "__main__":
    job = sys.argv[1]
    binary = sys.argv[2] if len(sys.argv) > 2 else "a4"
    parts = job.split("_")
    t0 = time.time()
    tot = bad = 0

    def go(*a, **kw):
        global tot, bad
        t, b = matrix(*a, binary=binary, **kw)
        tot += t
        bad += b

    if job == "a_trial":
        # with trial division: every n < 2e6 (the path that answers "prime")
        go("a_sieve.txt", MODES4, KS4, BS4, reps=1)
    elif job.startswith("a_notrial_"):
        # a_notrial_MODE_REPS : one mode per job to keep each job short
        go("a_sieve.txt", [MODE_BY_NAME[parts[2]]], KS4, BS4, extra=["--no-trial"], reps=int(parts[3]))
    elif job.startswith("a_extra_"):
        # a_extra_N : unusual bounds and targets on every 5th prime below 2e6, part N
        nums = [l.strip() for l in open(os.path.join(LISTS, "a_sieve.txt"))][:: 5]
        bs = [[1, 2, 3, 5], [47, 53, 97, 211], [1021, 1031, 65536, 2000000]][int(parts[2])]
        go("a_sieve.txt", [[], ["-J"], ["-S"], ["--no-sqft3"]], [1, 2, 5, 40, 1000], bs, extra=["--no-trial"], reps=1, numbers=nums, label="a_sieve[::5]")
    elif job.startswith("a_k4096"):
        nums = [l.strip() for l in open(os.path.join(LISTS, "a_sieve.txt"))][:: 25]
        go("a_sieve.txt", MODES4, [4096], [None, 64, 1000000], extra=["--no-trial"], reps=1, numbers=nums, label="a_sieve[::25]")
    elif job.startswith("b_trial_"):
        for ln in ("b_random_30_64.txt", "b_near_powers.txt", "b_structured.txt"):
            go(ln, [MODE_BY_NAME[parts[2]]], KS4, BS4, reps=int(parts[3]))
    elif job.startswith("b_notrial_"):
        for ln in ("b_random_30_64.txt", "b_near_powers.txt", "b_structured.txt"):
            go(ln, [MODE_BY_NAME[parts[2]]], KS4, BS4, extra=["--no-trial"], reps=int(parts[3]))
    elif job.startswith("b_extra_"):
        bs = [[1, 2, 3, 47], [53, 1021, 1031, 65536]][int(parts[2])]
        for ln in ("b_near_powers.txt", "b_structured.txt"):
            go(ln, [[], ["-J"], ["-S"], ["--no-sqft3"]], [1, 2, 5, 40, 500, 1000, 2000, 4096], bs + [None, 1000000], reps=1)
            go(ln, [[], ["-J"]], [1, 5, 1000, 4096], bs + [None, 1000000], extra=["--no-trial"], reps=1)
    elif job.startswith("c_"):
        # c_GROUP_MODE_REPS
        lo, hi = {"S": (0, 600), "M": (601, 1600), "L": (1601, 2500), "XL": (2501, 4500)}[parts[1]]
        nums = load_group("c_", lo, hi)
        modes = MODES4 if parts[2] == "all" else [MODE_BY_NAME[parts[2]]]
        go("c_*", modes, KS4, BS4, reps=int(parts[3]), numbers=nums, label="c_%s(%d..%d bits)" % (parts[1], lo, hi))
    elif job.startswith("cx_"):
        # cx_GROUP : unusual bounds and targets
        lo, hi = {"S": (0, 600), "M": (601, 1600), "L": (1601, 2500), "XL": (2501, 4500)}[parts[1]]
        nums = load_group("c_", lo, hi)
        ks = [1, 5, 40, 500, 1000] if parts[1] in ("S", "M") else [1, 40, 500]
        go("c_*", [[], ["-J"], ["-S"]], ks, [None, 2, 3, 53, 1000000], reps=1, numbers=nums, label="c_%s(%d..%d bits)" % (parts[1], lo, hi))
    elif job.startswith("d_"):
        # d_GROUP_MODE_REPS
        ln = {"le4096": "d_vectors_le4096.txt", "8192": "d_vectors_8192.txt", "16384": "d_vectors_16384.txt"}[parts[1]]
        modes = MODES4 if parts[2] == "all" else [MODE_BY_NAME[parts[2]]]
        if parts[1] == "le4096":
            go(ln, modes, KS4, BS4, reps=int(parts[3]))
        elif parts[1] == "8192":
            go(ln, modes, [20, 128, 256], [None, 64, 1000000], reps=int(parts[3]))
        else:
            go(ln, modes, [128] if parts[2] != "def" else [20, 128, 256], [None] if parts[2] != "def" else [None, 64, 1000000], reps=int(parts[3]))
    elif job == "san_a":
        # reduced sets for the sanitizer build (address + undefined behaviour)
        nums = [l.strip() for l in open(os.path.join(LISTS, "a_sieve.txt"))][:: 10]
        go("a_sieve.txt", MODES4, [20, 128, 256, 1000], [None, 64, 1000000], extra=["--no-trial"], reps=1, numbers=nums, label="a_sieve[::10]")
        go("a_sieve.txt", [[]], [128], [None, 64], reps=1, numbers=nums, label="a_sieve[::10]")
    elif job == "san_b":
        for ln in ("b_near_powers.txt", "b_structured.txt"):
            go(ln, MODES4, [20, 128, 1000, 4096], [None, 64, 1000000], reps=1)
            go(ln, MODES4, [20, 128, 1000], [None, 2, 1000000], extra=["--no-trial"], reps=1)
        nums = [l.strip() for l in open(os.path.join(LISTS, "b_random_30_64.txt"))][:: 5]
        go("b_random_30_64.txt", MODES4, [20, 128, 256], [None, 1000000], reps=1, numbers=nums, label="b_random[::5]")
    elif job == "san_c":
        go("c_*", MODES4, [20, 128, 256, 1000], [None, 64, 1000000], reps=1, numbers=load_group("c_", 0, 600), label="c_S(0..600 bits)")
        go("c_*", MODES4, [128, 256], [None, 1000000], reps=1, numbers=load_group("c_", 601, 1600), label="c_M(601..1600 bits)")
        go("c_*", [[], ["-J"], ["-S"]], [128], [None, 1000000], reps=1, numbers=load_group("c_", 1601, 2500), label="c_L(1601..2500 bits)")
        go("c_*", [[], ["-J"]], [128], [None], reps=1, numbers=load_group("c_", 2501, 6000), label="c_XL+extreme(2501..6000 bits)")
        go("d_vectors_le4096.txt", [[], ["-J"]], [128], [None], reps=1)
    elif job.startswith("cext_"):
        # the extreme least-non-residue primes (1422 .. 5853 bits)
        modes = MODES4 if parts[1] == "all" else [MODE_BY_NAME[parts[1]]]
        go("c_extreme.txt", modes, KS4, BS4, reps=int(parts[2]))
    else:
        raise SystemExit("unknown job")
    print("JOB %s: %d decisions, %d anomalies, %.0f s" % (job, tot, bad, time.time() - t0))
