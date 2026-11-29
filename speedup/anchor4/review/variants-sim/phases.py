#!/usr/bin/env python3
"""Load the phase timings of a4_phase (several passes) and reduce them to one record per input:
per-phase minimum over the passes, in units of one Miller-Rabin round (minimum over the passes
of the in-process measurement mr_rounds(n, 8)/8, the same quantity as mr1_ms of `a4 bench`)."""
import glob, os, statistics as st
from planner import HERE, parse_plan_line

PHASES = ["trial", "setup", "choose", "chain1", "scomp", "chain2", "tcomp", "final", "tables", "ring", "scalar", "cleanup"]


def load_phase(bits, suffix=""):
    runs = []
    for path in sorted(glob.glob(os.path.join(HERE, f"phase_{bits}{suffix}_run*.txt"))):
        rows = []
        for line in open(path):
            if not line.strip():
                continue
            d = parse_plan_line(line)
            why = d["why"]
            # why= is followed by the extra fields
            tail = line.split("why=", 1)[1]
            d["why"] = tail.split(" mr1_ns=")[0].strip()
            d["mr1_ns"] = float(tail.split("mr1_ns=")[1].split()[0])
            d["ph"] = [float(x) for x in tail.split("ph=")[1].split()[0].split(",")]
            d["time_ns"] = float(d["time_ns"])
            rows.append(d)
        runs.append(rows)
    n = len(runs[0])
    out = []
    for i in range(n):
        mr = min(r[i]["mr1_ns"] for r in runs)
        ph = [min(r[i]["ph"][j] for r in runs) for j in range(len(PHASES))]
        # everything after the last timer (only the fall-back test is of any size)
        rest = min(r[i]["time_ns"] - sum(r[i]["ph"]) for r in runs)
        tot = min(r[i]["time_ns"] for r in runs)
        d = dict(runs[0][i])
        d.update(mr1=mr, phu={name: p / mr for name, p in zip(PHASES, ph)}, rest=rest / mr, total=tot / mr,
                 dlp_runs=[int(r[i]["dlp"]) for r in runs], mul_runs=[int(r[i]["mul"]) for r in runs],
                 sqr_runs=[int(r[i]["sqr"]) for r in runs])
        out.append(d)
    return out


if __name__ == "__main__":
    from explore1 import load_results
    for bits in (512, 1024, 2048, 4096):
        ph = load_phase(bits)
        res = load_results(bits)
        mine = [p["total"] for p in ph]
        off = [r["units"] for r in res]
        d = [a - b for a, b in zip(mine, off)]
        print(f"{bits}: official mean {st.mean(off):.3f}  a4_phase mean {st.mean(mine):.3f} ({st.mean(mine)/st.mean(off)-1:+.1%});"
              f" per-input diff mean {st.mean(d):+.3f} sd {st.pstdev(d):.3f} max|d| {max(abs(x) for x in d):.2f};"
              f" mr1 official {st.mean(r['mr1'] for r in res)*1e3:.1f} us, mine {st.mean(p['mr1'] for p in ph)/1e3:.1f} us")
        ssum = {name: st.mean(p["phu"][name] for p in ph) for name in PHASES}
        print("    mean phase cost in MR units: " + "  ".join(f"{k}={v:.3f}" for k, v in ssum.items()) + f"  rest={st.mean(p['rest'] for p in ph):.3f}")
