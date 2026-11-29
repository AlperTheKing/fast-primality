"""Measure fixed-size holdouts and verify each anchored plan with a CRT witness."""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from exact import evaluate, factors
from scan import HERE, decide, fields

MR_TRIALS = 16_384
ANCHOR_TRIALS = 262_144


def binomial_upper(n, p, x):
    """P[Binomial(n, p) >= x], summing from the nearer tail in log-PMF scale."""
    if x == 0:
        return 1.0
    lower = x <= n * p
    k = x - 1 if lower else x
    log_pmf = (math.lgamma(n+1) - math.lgamma(k+1) - math.lgamma(n-k+1)
               + k*math.log(p) + (n-k)*math.log1p(-p))
    term = total = 1.0
    if lower:
        while k and term > 1e-16*total:
            term *= k*(1-p) / ((n-k+1)*p)
            k -= 1
            total += term
    else:
        while k < n and term > 1e-16*total:
            term *= (n-k)*p / ((k+1)*(1-p))
            k += 1
            total += term
    tail = math.exp(log_pmf + math.log(total))
    return 1.0-tail if lower else tail


def strong_liars(n):
    """Enumerate the same support [1,n-1] as mr_rounds(), with Python integers."""
    d = n-1
    s = 0
    while d % 2 == 0:
        s += 1
        d //= 2
    count = 0
    for b in range(1, n):
        z = pow(b, d, n)
        if z == 1 or z == n-1:
            count += 1
            continue
        for _ in range(s-1):
            z = z*z % n
            if z == n-1:
                count += 1
                break
    return count


def plan_signature(f):
    # Candidate anchor fields on fallback rows are unused by the MR decision.
    if f["fallback"] == "1":
        return int(f["error<"].removeprefix("2^-")), int(f["ring"]), int(f["scalar"]), f["why"]
    return (int(f["error<"].removeprefix("2^-")), int(f["ring"]), int(f["scalar"]),
            f["chain"], f["sa"], f["ta"], int(f["dm"]), int(f["dp"]), int(f["D"]),
            int(f["a"]), int(f["c"]))


def trials(n, flags, count, signature):
    # A file for stdin lets Python stream stdout while the single A4 instance runs.
    with tempfile.TemporaryFile() as data:
        data.write((str(n) + "\n").encode() * count)
        data.seek(0)
        args = [HERE / "a4", "--no-trial", "--no-sqft3", *flags, "-v"]
        with subprocess.Popen(args, stdin=data, stdout=subprocess.PIPE) as proc:
            accepted = lines = 0
            example = None
            for line in proc.stdout:
                lines += 1
                if line.startswith(b"composite "):
                    continue
                f = fields(line.decode().rstrip())
                if f["verdict"] != "probable-prime" or plan_signature(f) != signature:
                    raise ValueError((n, line))
                accepted += 1
                if example is None:
                    example = line.decode().rstrip()
            if proc.wait() != 0 or lines != count:
                raise ValueError((n, proc.returncode, lines, count))
    E = signature[0]
    bound = 2.0**-E
    return dict(n=n, factors=factors(n), flags=flags, trials=count, accepts=accepted, E=E,
                frequency=accepted/count, ratio=(accepted/count)/bound,
                p_upper=binomial_upper(count, bound, accepted), os_example=example)


def replay_line(binary, n, flags, coins):
    env = dict(os.environ, A4_REPLAY_COINS=",".join(map(str, coins)))
    args = [binary, "-v", "--no-trial", "--no-sqft3", *flags, str(n)]
    return subprocess.check_output(args, env=env, text=True).strip()


def missing_mr_examples(rows, replay):
    for row in rows:
        if row["os_example"] is None:
            rounds = row.get("mr_rounds", 1)
            line = replay_line(replay, row["n"], row["flags"], [1]*rounds)
            info = fields(line)
            assert info["verdict"] == "probable-prime"
            assert plan_signature(info) == (row["E"], 0, rounds, "miller-rabin (anchors too small)")
            row["replay_example"] = line


def anchored_cases(scan, replay, supplement=None):
    # Default bound at k=6 plus B=2 at k=8 for any new modulus.
    # B=2 keeps the three-prime input's common 2-anchor.
    seen = set()
    records = [supplement] if supplement else [scan["scans"][1], scan["scans"][3]]
    for record in records:
        flags = record["flags"]
        bound = int(flags[flags.index("-B")+1]) if "-B" in flags else 2048
        for n, a, c, R, r in record["anchored"]:
            if n in seen:
                continue
            seen.add(n)
            kept = {q: v for q, v in factors(n-1).items() if q <= bound
                    and pow(a, (n-1)//q, n) != 1}
            # All these positive or zero-probability scan cases retain only
            # small q and fit the implementation's tested-level caps.
            assert all(q <= 48 and q**v <= (65536 if q == 2 else 1048576) for q, v in kept.items())
            dm = math.prod(q**v for q, v in kept.items())
            plan = evaluate(n, a, c, dm, R, r)
            rec = dict(n=n, flags=flags, a=a, c=c, dm=dm, R=R, r=r, **plan)
            if plan["witness"] is not None:
                coords = list(plan["witness"])*R + [1]*r
                cli = replay_line(replay, n, flags, coords)
                f = fields(cli)
                assert f["verdict"] == "probable-prime" and f["fallback"] == "0"
                signature = plan_signature(f)
                assert signature[1:] == (R, r, "scalar", ".".join(f"{q}^{v}" for q,v in kept.items()),
                                         "-", dm, 1, dm, a, c)
                assert plan["probability"] <= 2**-signature[0]
                rec.update(replay_plan=cli, signature=signature)
            yield rec


def supplemental(scan, replay):
    # Measure fallback accepts discovered in the higher-target pilot scans.
    extra_mr = []
    for rec in scan["scans"][1:]:
        anchored = {v[0] for v in rec["anchored"]}
        for n in sorted(set(rec["hits"])-anchored):
            k = int(rec["flags"][rec["flags"].index("-k")+1])
            rounds = (k+1)//2
            obs = trials(n, rec["flags"], MR_TRIALS, (2*rounds, 0, rounds, "miller-rabin (anchors too small)"))
            obs["liars"] = strong_liars(n)
            obs["mr_rounds"] = rounds
            extra_mr.append(obs)
    # Repeat a known ring-only input at the high end of the requested range.
    flags = ["-k", "12", "-S"]
    info = fields(decide([3277], flags, verbose=True)[0])
    assert info["fallback"] == "0" and int(info["ring"]) > 0
    values = [int(info[key]) for key in ("a", "c", "ring", "scalar")]
    rec = dict(flags=flags, anchored=[[3277, *values]])
    case, = anchored_cases(scan, replay, supplement=rec)
    case["observation"] = trials(case["n"], flags, ANCHOR_TRIALS, case["signature"])
    return extra_mr, case


def main():
    scan = json.loads((HERE/"scan.json").read_text())
    with tempfile.TemporaryDirectory(dir=HERE) as build:
        replay = Path(build)/"replay"
        subprocess.run(["cc", "-isystem", "/opt/homebrew/opt/gmp/include", "-O2", "-std=c11",
                        HERE/"replay.c", "-L/opt/homebrew/opt/gmp/lib", "-lgmp", "-lm", "-o", replay], check=True)
        plans = list(anchored_cases(scan, replay))
        extra_mr, extra_case = supplemental(scan, replay)
        positives = {p["n"] for p in plans if p["probability"]}
        ns = sorted(positives.union(scan["scans"][0]["hits"]))
        mr = []
        for n in ns:
            obs = trials(n, ["-k", "1"], MR_TRIALS, (2, 0, 1, "miller-rabin (anchors too small)"))
            obs["liars"] = strong_liars(n)
            assert 4*obs["liars"] <= n-1
            mr.append(obs)
        missing_mr_examples(mr + extra_mr, replay)
    print(len(mr), "Miller-Rabin rows", flush=True)
    for p in plans:
        if p["probability"]:
            p["observation"] = trials(p["n"], p["flags"], ANCHOR_TRIALS, p["signature"])
            print(p["n"], p["observation"]["accepts"], "/", ANCHOR_TRIALS, flush=True)
    (HERE/"measurements.json").write_text(json.dumps({"mr": mr, "extra_mr": extra_mr, "anchored": plans, "extra_anchored": extra_case},
                                                      default=str, indent=2) + "\n")


if __name__ == "__main__":
    main()
