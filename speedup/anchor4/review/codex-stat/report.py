"""Render the Markdown report from the saved scan, certificates and holdout counts."""
import json
import math
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def table(labels, rows):
    def line(values):
        return "| " + " | ".join(map(str, values)) + " |"
    return "\n".join([line(labels), line(["---"] * len(labels)), *(line(row) for row in rows)])


def factor_string(factors):
    return " × ".join(str(p) if e == 1 else f"{p}^{e}" for p, e in factors.items())


def p_value(row):
    if row["accepts"] == 0:
        return "1"
    if row["p_upper"] > 0.999999:
        return ">0.999999"
    return f"{row['p_upper']:.6f}"


def prediction(t, p):
    """Central 95% count interval by recurrence from the zero-count mass."""
    mass = math.exp(t*math.log1p(-p))
    cdf = mass
    k = 0
    limits = []
    for alpha in (0.025, 0.975):
        while cdf < alpha:
            mass *= (t-k)*p / ((k+1)*(1-p))
            k += 1
            cdf += mass
        limits.append(k)
    return f"{limits[0]}–{limits[1]}"


def render():
    primes = read("prime_results.json")
    pilot = read("scan.json")
    data = read("measurements.json")
    mr = data["mr"]
    extra_mr = data["extra_mr"]
    base_cases = [p for p in data["anchored"] if "observation" in p]
    anchored = sorted([*base_cases, data["extra_anchored"]], key=lambda p: (p["n"], p["R"], p["r"]))
    aobs = [p["observation"] for p in anchored]
    all_obs = [*mr, *extra_mr, *aobs]
    worst = max(all_obs, key=lambda v: v["ratio"])
    worst_a = max(aobs, key=lambda v: v["ratio"])
    t_mr, t_a = mr[0]["trials"], aobs[0]["trials"]
    expected = sum(float(Fraction(p["probability"]))*p["observation"]["trials"] for p in anchored)
    total_a = sum(r["accepts"] for r in aobs)
    prime_n = sum(primes["counts"].values())
    configs = len(primes["runs"])
    failures = [(r["target"], r["mode"], r["no_trial"], f["n"]) for r in primes["runs"] for f in r["failures"]]
    weak = sum(len(r["weak_bounds"]) for r in primes["runs"])
    distinct = {r["n"] for r in all_obs}
    seen = {r["n"] for r in all_obs if r["accepts"]}
    sections = [f"""# A4 statistical validation

**A4 rejected {len(failures):,} primes in {prime_n*configs:,} decisions.** The largest observed composite acceptance frequency divided by its printed bound was **{worst['ratio']:.6f}** for **{worst['n']}** ({worst['accepts']:,}/{worst['trials']:,}, one-sided binomial *p* = {p_value(worst)}). The composite experiment covered {sum(r["trials"] for r in all_obs):,} fresh decisions across {len(all_obs)} input-and-plan combinations. {len(seen)} of {len(distinct)} distinct composites produced a probable-prime verdict in these trials.

Across {len(anchored)} anchored plans on {len(base_cases)} distinct composites, A4 returned probable-prime **{total_a} times**, against **{expected:.2f} expected** from exact enumeration. The largest anchored frequency-to-bound ratio was **{worst_a['ratio']:.6f}** for {worst_a['n']}. The smallest one-sided bound-test *p* across all configurations was {min(r['p_upper'] for r in all_obs):.6f}.

## Prime decisions

Each input ran in the full product of four modes (default, `-S`, `-J`, `--no-sqft3`), three targets (`-k 20`, `128`, `256`), and two trial settings (on and `--no-trial`). Both `prime` and `probable-prime` count as accepted. The driver checked one output per input and verified the printed exponent on every probable-prime line."""]

    names = dict(sieve="All primes below 1,000,000", mersenne="Mersenne", proth="Proth", random="Random, 64–1024 bits")
    rows = []
    for group, count in primes["counts"].items():
        vs = [r["verdicts"][group] for r in primes["runs"]]
        rows.append((names[group], f"{count:,}", f"{count*configs:,}", f"{sum(v['prime'] for v in vs):,}",
                     f"{sum(v['probable'] for v in vs):,}", sum(v["composite"] for v in vs)))
    sections.append(table(("Family", "Inputs", "Decisions", "prime", "probable-prime", "composite"), rows))
    rows = []
    for target in (20, 128, 256):
        cells = []
        for off in (False, True):
            configs_at_k = [r for r in primes["runs"] if r["target"] == target and r["no_trial"] == off]
            triples = {tuple(sum(v[col] for v in r["verdicts"].values()) for col in ("prime","probable","composite"))
                       for r in configs_at_k}
            if len(triples) == 1:
                cells.append(" / ".join(f"{v:,}" for v in next(iter(triples))))
            else:
                cells.append("See individual modes in prime_results.json")
        rows.append((target, *cells))
    sections += ["Each table entry below gives **prime / probable-prime / composite per mode**. All four modes contributed a separate run to each column.",
                 table(("Target", "Trial on", "Trial off"), rows)]
    sections.append(f"The rejected-prime list is **{failures or 'empty'}**. There were **{weak}** probable-prime exponents below target.")
    triples = ", ".join(f"({v['h']}, {v['m']}, {v['witness']})" for v in primes["proth"])
    sections.append(f"""The small-prime list came from an independent sieve of Eratosthenes. For each Mersenne exponent {', '.join(map(str,primes['mersenne_p']))}, trial division proved the exponent prime and the Lucas–Lehmer recurrence gave zero after exactly *p* − 2 iterations.

For the six Proth primes *n* = *h*·2^*m* + 1, each odd *h* satisfies 0 < *h* < 2^*m*. The triples (*h*, *m*, witness) were {triples}. In each case Python verified that the witness raised to (*n* − 1)/2 was −1 modulo *n*.

The random corpus contained one prime at each of {', '.join(map(str,primes['random_bits']))} bits. Candidates and the 40 distinct Miller–Rabin bases for each passing candidate came from separate reproducible pseudorandom streams. Candidate construction used *n* = 2*tq* + 1 with a recursively certified prime *q* > √*n*. This samples primes with a known large factor of *n* − 1. After Miller–Rabin, a Pocklington witness certified each accepted input, with trial division at the leaves. The corpus file contains the numbers, witnesses and seeds. [Certificates and per-configuration results](prime_results.json)""")

    sections.append(f"""## Composite scan and sampling

The sieve identified **{pilot['tested_per_scan']:,} odd composites** in 3 ≤ *n* < 200,000. Each scan passed all of them to the unmodified CLI once with `-v --no-trial --no-sqft3`. “Deterministic” counts rejections before random rounds. The last column counts probable-prime verdicts in discovery only.""")
    sections.append(table(("Additional flags", "Deterministic", "MR fallback", "Anchored", "Pilot accepts"),
                          [("`"+" ".join(s["flags"])+"`", *(f"{s['branches'].get(key,0):,}" for key in ("deterministic","fallback","anchored")),len(s["hits"])) for s in pilot["scans"]]))
    sections.append(f"""At `-k 1`, the planner prefers a single Miller–Rabin round on every surviving input. The 223 odd squares exit first. On fallback, `-v` reports `fallback=1` and the number of MR bases in `scalar`. At `-S -k 6` with the ordinary bound (*B* = 2048), 14 composites reach an A4 ring round. Limiting anchor discovery to *B* = 2 and raising the target to 8 adds a three-prime case, 29341, whose fixed base has different orders across its factors when more anchors are proposed.

The one-round MR holdout includes every `-k 1` pilot hit and all {len(base_cases)} distinct inputs with positive enumerated anchored probability. The higher-target MR table includes the fallback hits from the other pilots. The anchored holdout includes all positive standard-bound `-S -k 6` cases, the additional three-prime case, and a `-k 12` run on 3277 to exercise a scalar round. Every frequency uses fresh OS coins (`arc4random_buf` on this build) and repeated decimal lines on standard input to one unmodified A4 process per row. All workloads ran serially. Discovery decisions and witness replays are excluded from every frequency and *p*-value. [Pilot inputs and results](scan.json)

For each row, let *x* be the number accepted in *T* decisions and *b* = 2^(−*E*) the printed bound. The one-sided test uses the null hypothesis *p* ≤ *b* against the alternative *p* > *b*. The reported value is Pr[Binomial(*T*, *b*) ≥ *x*], the largest upper-tail probability under H₀. “Ratio” is (*x* / *T*) / *b*. A zero count gives *p* = 1 for this test. Values above 0.999999 are displayed at that threshold. All tests are individual and unadjusted. [Counts, plan transcripts and numeric results](measurements.json)""")
    sections.append(f"""## Miller–Rabin frequencies

All {len(mr)} rows below use `-k 1`, `ring=0 scalar=1 fallback=1`, **E = 2**, **bound = 0.25**, and **T = {t_mr:,}**. The exact-frequency column counts passing bases by enumerating every allowed base from 1 through *n* − 1, including both endpoints. Factorizations are by trial division and exponents indicate repeated prime factors.""")
    def mr_values(v):
        exact = Fraction(v["liars"],v["n"]-1)**v.get("mr_rounds",1)
        return (v["n"], factor_string(v["factors"]), v["accepts"], f"{v['frequency']:.7f}",
                f"{float(exact):.7f}", f"{v['ratio']:.6f}", p_value(v))
    sections.append(table(("n","Factorization","Accepts","Frequency","Exact frequency","Ratio","One-sided p"),
                          [mr_values(v) for v in mr]))
    sections.append(f"The higher-target MR fallback used {t_mr:,} fresh trials per row. Its exact complete-decision frequency raises the enumerated one-base frequency to the printed number of MR rounds.")
    sections.append(table(("n","Factorization","Additional flags","MR rounds","E","Bound","Accepts","Frequency","Exact frequency","Ratio","One-sided p"),
                          [(v["n"],factor_string(v["factors"]),"`"+" ".join(v["flags"])+"`",v["mr_rounds"],v["E"],
                            f"1/{2**v['E']}",*mr_values(v)[2:]) for v in extra_mr]))
    pilot_hits = {n for row in pilot["scans"] for n in row["hits"]}
    discovery_only = sorted((distinct - seen) & pilot_hits)
    if discovery_only:
        sections.append("The discovery scan accepted " + ", ".join(map(str, discovery_only))
                        + " and its fresh holdout recorded zero acceptances. The pilot hit is excluded from the table counts.")
    if worst in mr:
        exact = Fraction(worst["liars"],worst["n"]-1)
        sections.append(f"For {worst['n']}, exactly {worst['liars']:,} of {worst['n']-1:,} bases pass (true probability {exact} ≈ {float(exact):.7f}). Its empirical fraction was {worst['frequency']:.7f} against a bound of {2**-worst['E']:.6g}.")

    sections.append(f"""## Anchored frequencies and printed plans

Each row uses `-S --no-trial --no-sqft3`, **T = {t_a:,}**, a fixed scalar chain and no torus anchors (`ta=-`, *d′* = 1). The printed scalar anchor list determines *d* = *D*. *R* and *r* count ring and scalar rounds. *B* = 2048 is the ordinary bound for this range.

On a composite verdict the production CLI omits *E* and parts of the plan. To read the full verbose line for rare decisions, a separate diagnostic build consumed an enumerated accepting ring witness and scalar base 1. It includes the same CLI and decision code. The harness verified each printed plan against the enumerated parameters and checked the same fields in every actual OS-random acceptance. Original OS transcripts and diagnostic transcripts have separate fields in the data. The diagnostic also supplied an MR plan transcript where the holdout had zero hits. [Replay source](replay.c)""")
    rows = []
    for p in anchored:
        o, flags = p["observation"], p["flags"]
        rows.append((p["n"], flags[1], flags[flags.index("-B")+1] if "-B" in flags else 2048, p["signature"][4],
                     f"{p['R']}, {p['r']}", o["E"], f"1/{2**o['E']}", o["accepts"], f"{o['frequency']:.8f}",
                     f"{o['ratio']:.6f}", p_value(o)))
    sections.append(table(("n","k","B","Scalar anchors","R, r","E","Bound","Accepts","Frequency","Ratio","One-sided p"),rows))
    sections.append(r"""## Exact anchored decisions

Lemma 2 counts the scalar liars. The Python enumeration visits each local scalar group *Lᵢ*, records each tested power as an exponent of the fixed anchor, and counts Chinese remainder tuples with matching exponents across factors. It verifies the resulting count against the equality in Lemma 2 and divides by *n* − 1.

Lemma 3 gives an upper bound. To obtain an equality for each plan, the enumerator visits every member of each cyclic local Frobenius kernel *Hᵢ*. It tests the norm projections, requires an odd label at 2, matches anchor labels across factors, and requires the product of local Jacobi signs to be −1. These tests count every accepted ring residue. Writing *U* for the number of ring units, the exact ring denominator is *n*² − 1 − *U*/2. The sampler redraws (0,0) and positive-Jacobi units. Every nonzero nonunit stays in the denominator because it terminates the round with a rejection. For each fixed plan the complete probability is `P_ring^R × P_scalar^r` by independence. [Lemmas 2 and 3](../../PROOF.md) · [Python enumeration](exact.py)""")
    rows = []
    for p in anchored:
        prob = float(Fraction(p["probability"]))
        rows.append((p["n"],p["flags"][1], f"{p['a']}, {p['c']}", p["ring_probability"], p["scalar_probability"],
                     p["probability"], f"{t_a*prob:.5g}", p["observation"]["accepts"], prediction(t_a,prob)))
    sections.append(table(("n","k","a, c","Ring probability","Scalar probability per round","Complete probability",
                           "Expected accepts","Observed","Central 95% count range"),rows))
    zero = [str(p["n"]) for p in data["anchored"] if p["probability"] == "0"]
    sections.append(f"""The last column is a binomial prediction interval for a fresh count at the exact complete-decision probability. For example, 29341 = 13 × 37 × 61 requires both a ring and a scalar success, giving (18/1203949) × (9/163) = 162/196243687. At this sample size most rows expect fewer than one success. Three additional default-bound `-S -k 6` inputs reached the ring round but had zero eligible tuples in the exact enumeration ({', '.join(zero)}).

## Reproduction

From `speedup/anchor4` on the reviewed Apple arm64 environment (Apple clang 21.0.0, GMP 6.3.0, Python 3.15.2), run the commands below sequentially. The saved `scan.json` fixes the cohort of this report. Rerunning the scan draws fresh discovery coins and can select different MR rows. The prime certificates are reproducible from their saved seeds. OS-random decisions vary on rerun.

```sh
cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=c11 a4.c -L/opt/homebrew/opt/gmp/lib -lgmp -lm -o review/codex-stat/a4
python3 -B review/codex-stat/primes.py
python3 -B review/codex-stat/scan.py
python3 -B review/codex-stat/measure.py
python3 -B review/codex-stat/report.py
```

Reviewed source SHA-256 for `a4.c` was `4c12640c0d5f342ab69f3fd51cc2033e0a105c1286e7c2c91c7e3bd5a58f03fe`. Its included `sqft3_fast.c` was `d978dd0340c40b111fdcde67d27b85cb22db657cff2dfd079a3635f4817a8151`. The production binary and review artifacts live in this directory.""")
    return "\n\n".join(sections) + "\n"


if __name__ == "__main__":
    (HERE / "REPORT.md").write_text(render())
