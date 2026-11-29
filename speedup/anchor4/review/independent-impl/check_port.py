#!/usr/bin/env python3
"""check_port.py CLINES_FILE K [extra opts...] -- validate c_planner_port.c_plan against saved C lines
(the *.clines.txt written by validate_plans.py):  <mode> <tag> <cls> | <c line>"""
import sys, collections
import a4_indep as A
import c_planner_port as P
from validate_plans import parse_line, parse_anchor_list

def main():
    path, K = sys.argv[1], int(sys.argv[2])
    extra = sys.argv[3:]
    no_trial = "--no-trial" in extra
    no_sqft3 = "--no-sqft3" in extra
    inputs = {}
    with open(sys.argv[1].replace(".clines.txt", "").replace(".json", "") and "inputs_stepB.txt") as f:
        for line in f:
            tag, cls, num = line.split()
            inputs.setdefault(tag, []).append(int(num))
    # the clines file keeps input order per mode: rebuild the order from inputs_stepB.txt
    order = []
    with open("inputs_stepB.txt") as f:
        for line in f:
            tag, cls, num = line.split()
            order.append((tag, cls, int(num)))
    st = collections.Counter()
    bad = 0
    with open(path) as f:
        lines = [l.rstrip("\n") for l in f]
    per_mode = collections.defaultdict(list)
    for l in lines:
        head, cl = l.split(" | ", 1)
        mode = head.split()[0]
        per_mode[mode].append(cl)
    for mode, cls_lines in per_mode.items():
        m = {"default": 0, "S": 1, "J": 2}[mode]
        assert len(cls_lines) == len(order)
        for (tag, cls, n), cl in zip(order, cls_lines):
            rec = parse_line(cl)
            cp = P.c_plan(n, K, m, no_sqft3=no_sqft3, no_trial=no_trial)
            stage = cp["stage"]
            st[mode + ":" + stage] += 1
            ok = True
            if stage == "fallback":
                ok = rec["fallback"] == 1
            elif stage == "reject":
                ok = rec["verdict"] == "composite" and rec["why"] == cp["why"] and rec["chain"] == cp.get("chain", "scalar")
            elif stage == "rounds":
                if rec["fallback"] == 1:
                    ok = False
                else:
                    ok = rec["chain"] == cp["chain"] and rec["ring"] == cp["R"] and rec["scalar"] == cp["r"] and rec["t"] == cp["t"]
                    if rec["verdict"] == "probable-prime":
                        ok = ok and rec["sa"] == P.fmt_list(cp["sa"]) and rec["ta"] == P.fmt_list(cp["ta"]) \
                            and rec["dm"] == str(cp["dm"]) and rec["dp"] == str(cp["dp"]) and rec["D"] == str(cp["D"]) \
                            and rec["E"] == cp["E"]
                        st[mode + ":plan-compared"] += 1
            elif stage in ("trial-prime", "trial-composite", "square"):
                ok = rec["why"] in ("trial", "square")
            if not ok:
                bad += 1
                if bad <= 10:
                    print("PORT MISMATCH", mode, tag, n)
                    print("   C   :", cl[:600])
                    print("   port:", {k: v for k, v in cp.items() if k not in ("kept_m", "kept_p", "n")})
    for k in sorted(st):
        print("  %-40s %d" % (k, st[k]))
    print("port mismatches:", bad)

if __name__ == "__main__":
    main()
