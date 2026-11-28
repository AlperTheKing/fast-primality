#!/usr/bin/env python3
"""postprocess.py PART... - merge the outputs of `structsweep sum` over disjoint
ranges and print the tables used in anchor_audit.md (markdown, to stdout).

Also writes the merged raw data next to the first argument's directory if
--out DIR is given: records.txt (all R lines) and summary.txt (merged T, C).
"""
import sys
from collections import Counter, defaultdict
from fractions import Fraction

args = sys.argv[1:]
outdir = None
if args[0] == "--out":
    outdir, args = args[1], args[2:]

R, T, C = [], {}, Counter()
for fn in args:
    for ln in open(fn):
        w = ln.split()
        if w[0] == "R":
            R.append(w)
        elif w[0] == "C":
            C[w[1]] += int(w[2])
        elif w[0] == "T":
            key = (w[1], int(w[2]), int(w[3]))
            elig, num, den, nfirst, nbest = int(w[4]), int(w[5]), int(w[6]), int(w[7]), int(w[8])
            val = Fraction(num, den) if den else None
            cur = T.get(key)
            if cur is None:
                T[key] = [elig, val, nfirst, nbest]
            else:
                cur[0] += elig
                if val is not None and (cur[1] is None or val > cur[1]):
                    cur[1], cur[2], cur[3] = val, nfirst, nbest
                elif val is not None and val == cur[1]:
                    cur[2] = min(cur[2], nfirst) if cur[3] else nfirst
                    cur[3] += nbest
R.sort(key=lambda w: int(w[1]))

if outdir:
    with open(outdir + "/records.txt", "w") as f:
        f.write("# R N (N mod 8) r factorisation spf sq tri q16 carm s phi L M F c2 c3 P\n")
        for w in R:
            f.write(" ".join(w) + "\n")
    with open(outdir + "/summary.txt", "w") as f:
        for k in sorted(C):
            f.write(f"C {k} {C[k]}\n")
        for (proc, td, lvl), (elig, val, nfirst, nbest) in sorted(T.items()):
            f.write(f"T {proc} {td} {lvl} {elig} {val} {nfirst} {nbest}\n")


def rec(w):
    d = dict(N=int(w[1]), cls=int(w[2]), r=int(w[3]), fac=w[4], spf=int(w[5]), sq=int(w[6]),
             tri=int(w[7]), q16=int(w[8]), carm=int(w[9]), s=int(w[10]), phi=int(w[11]),
             L=int(w[12]), M=int(w[13]), F=int(w[14]), c2=int(w[15]), c3=int(w[16]))
    d["proc"] = "S7" if d["cls"] in (3, 7) else ("Phi4" if d["cls"] == 5 else "Phi8")
    if d["proc"] == "S7":
        d["round"] = Fraction(d["L"], d["phi"])
        d["P"] = d["round"] ** 7
    elif d["sq"] or d["F"] == 0:
        d["P"] = Fraction(0)
    elif d["proc"] == "Phi4":
        d["P"] = Fraction(d["F"] * d["c2"] ** 3, d["M"] ** 4)
    else:
        d["P"] = Fraction(d["F"] * d["c3"] ** 2, d["M"] ** 3)
    return d


recs = [rec(w) for w in R]
print("## Consistency counters (all odd composites below the sweep limit)\n")
print("| counter | value |\n|---|---:|")
for k in sorted(C):
    print(f"| {k} | {C[k]} |")

print("\n## Maximum over eligible N, by procedure, trial-division bound and screens\n")
print("`lvl` 0: square screen only; 1: also 8N+1; 2: also 16N+9 (for N = 1 mod 8). "
      "S7 column: maximal liar density per round; Phi4/Phi8: maximal full acceptance probability.\n")
print("| procedure | trial division up to | lvl | eligible composites | maximum | as decimal | first N | how many attain it |")
print("|---|---:|---:|---:|---:|---:|---:|---:|")
for (proc, td, lvl), (elig, val, nfirst, nbest) in sorted(T.items()):
    if val is None:
        print(f"| {proc} | {td} | {lvl} | 0 | - | - | - | - |")
        continue
    dec = float(val) ** 7 if proc == "S7" else float(val)
    note = f"{val} per round, ^7 = {dec:.4e}" if proc == "S7" else f"{val}"
    print(f"| {proc} | {'none' if td == 1 else td} | {lvl} | {elig} | {note} | {dec:.4e} | {nfirst} | {nbest} |")

print("\n## Largest acceptance values after all screens, no trial division (records with P >= 1e-7)\n")
for proc in ("S7", "Phi4", "Phi8"):
    vals = defaultdict(list)
    for d in recs:
        if d["proc"] != proc or d["sq"] or d["tri"] or (d["cls"] == 1 and d["q16"]):
            continue
        if d["P"] >= Fraction(1, 10 ** 7):
            vals[d["P"]].append(d)
    print(f"### {proc}\n")
    print("| acceptance probability | decimal | per-round data | count below limit | r of the examples | first examples |")
    print("|---|---:|---|---:|---|---|")
    for v in sorted(vals, reverse=True)[:8]:
        ds = vals[v]
        d0 = ds[0]
        if proc == "S7":
            pr = f"L/phi = {d0['round']}"
        elif proc == "Phi4":
            pr = f"A = {Fraction(d0['F'], d0['M'])}, B = {Fraction(d0['c2'], d0['M'])}"
        else:
            pr = f"A = {Fraction(d0['F'], d0['M'])}, C = {Fraction(d0['c3'], d0['M'])}"
        rs = ",".join(f"{r}:{c}" for r, c in sorted(Counter(d["r"] for d in ds).items()))
        ex = "; ".join(f"{d['N']} = {d['fac'].replace('.', '·')}" for d in ds[:3])
        print(f"| {v if proc != 'S7' else str(d0['round']) + '^7'} | {float(v):.4e} | {pr} | {len(ds)} | {rs} | {ex} |")
    print()

print("## Every N below the limit that attains the maximum after all screens\n")
print("| procedure | N | factorisation | s | Carmichael | per-round data |")
print("|---|---:|---|---:|---|---|")
for proc, top in (("S7", Fraction(1, 4) ** 7), ("Phi4", Fraction(1, 2 ** 14)), ("Phi8", Fraction(1, 2 ** 14))):
    for d in recs:
        if d["proc"] == proc and not d["sq"] and not d["tri"] and not (d["cls"] == 1 and d["q16"]) and d["P"] == top:
            if proc == "S7":
                pr = f"L/phi = {d['L']}/{d['phi']} = 1/4"
            elif proc == "Phi4":
                pr = f"F/M = {d['F']}/{d['M']} = 1/4, c/M = {d['c2']}/{d['M']} = 1/16"
            else:
                pr = f"F/M = {d['F']}/{d['M']} = 1/4, c/M = {d['c3']}/{d['M']} = 1/64"
            print(f"| {proc} | {d['N']} | {d['fac'].replace('.', '·')} | {d['s']} | {'yes' if d['carm'] else 'no'} | {pr} |")

print("\n## What the screens remove (records with P >= 1e-7 that a screen rejects)\n")
print("The 16N+9 screen is applied only when N = 1 (mod 8); the rows marked 'not applied' show what "
      "it would remove in the other branches.\n")
print("| procedure | screen | count | largest acceptance among them | first N with that value | factorisation |")
print("|---|---|---:|---:|---:|---|")
for proc in ("S7", "Phi4", "Phi8"):
    for name, test in (("8N+1 square", lambda d: d["tri"]),
                       ("16N+9 square (and not 8N+1)", lambda d: d["q16"] and not d["tri"])):
        ds = [d for d in recs if d["proc"] == proc and not d["sq"] and test(d)]
        if not ds:
            continue
        if name.startswith("16") and proc != "Phi8":
            name += " - not applied in this branch"
        best = max(d["P"] for d in ds)
        d0 = next(d for d in ds if d["P"] == best)
        print(f"| {proc} | {name} | {len(ds)} | {float(best):.4e} | {d0['N']} | {d0['fac'].replace('.', '·')} |")

print("\n## Carmichael numbers below the limit\n")
carm = [d for d in recs if d["carm"]]
print(f"{len(carm)} Carmichael numbers in the sweep.\n")
print("| procedure (class) | r | count | rejected by a screen | largest acceptance after screens | attained at |")
print("|---|---:|---:|---:|---:|---|")
for proc in ("S7", "Phi4", "Phi8"):
    for r in sorted({d["r"] for d in carm if d["proc"] == proc}):
        ds = [d for d in carm if d["proc"] == proc and d["r"] == r]
        scr = [d for d in ds if d["tri"] or (d["cls"] == 1 and d["q16"])]
        ok = [d for d in ds if d not in scr]
        best = max((d["P"] for d in ok), default=Fraction(0))
        at = next((d for d in ok if d["P"] == best), None)
        print(f"| {proc} | {r} | {len(ds)} | {len(scr)} | {float(best):.4e} | "
              f"{at['N'] if at else '-'} |")
print("\nCarmichael numbers with all prime factors = 3 (mod 4):\n")
print("| N | factorisation | r | N mod 4 | branch | L | phi | liar density L/phi | 8N+1 square |")
print("|---:|---|---:|---:|---|---:|---:|---:|---|")
for d in carm:
    if all(int(p) % 4 == 3 for p in d["fac"].split(".")):
        print(f"| {d['N']} | {d['fac'].replace('.', '·')} | {d['r']} | {d['N'] % 4} | {d['proc']} | {d['L']} | {d['phi']} | "
              f"{Fraction(d['L'], d['phi'])} | {'yes (rejected)' if d['tri'] else 'no'} |")
