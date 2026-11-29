#!/usr/bin/env python3
"""Supplementary Monte-Carlo: the same planner replica and cost models on synthetic inputs, to
separate the effect of a variant from the luck of 100 inputs.

A synthetic input is the small-prime structure of n-1 and n+1 of a random prime n, sampled
directly: n mod 8 uniform on {1,3,5,7}; an odd prime q <= 4B divides n-1 with probability
1/(q-1) and n+1 with probability 1/(q-1) (exclusive), independently over q; higher powers with
probability 1/q each; the fixed element is a q-th power (anchor dropped) with probability 1/q,
independently for different fixed elements, except that for n = 3 mod 8 (c = -1, t = 1) every
odd torus anchor is dropped (finding F1) and that Norm(t + X) = 2 = a for (c, t) = (-1, 1) and
(2, 2).  The integer n itself is a random odd number of the right size and class (it only fixes
the bit patterns of the exponents in the operation counts).

Usage: montecarlo.py N [seed]   -> prints tables, writes mc_results.json
"""
import bisect, json, math, os, random, statistics as st, sys
import costmodel as cm
import planner as pl
import simulate as sim

HERE = os.path.dirname(os.path.abspath(__file__))


def primes_upto(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, bound + 1, i)))
    return [i for i in range(bound + 1) if sieve[i]]


class Sampler:
    def __init__(self, bits, rnd):
        self.bits, self.rnd = bits, rnd
        self.B = pl.anchor_bound(bits)
        self.odd = [p for p in primes_upto(4 * self.B) if p > 3]
        # cumulative hazard of "q divides n-1 or n+1" for q >= 5: probability 2/(q-1)
        self.H = []
        h = 0.0
        for q in self.odd:
            h += -math.log(1.0 - 2.0 / (q - 1))
            self.H.append(h)

    def geom(self, p):
        """number of extra successes with probability p each"""
        k = 0
        while self.rnd.random() < p:
            k += 1
        return k

    def sample(self, idx):
        rnd, bits = self.rnd, self.bits
        n8 = rnd.choice((1, 3, 5, 7))
        n = (rnd.getrandbits(bits) | (1 << (bits - 1))) & ~7 | n8
        if n8 == 1:
            v2m, v2p = 3 + self.geom(0.5), 1
        elif n8 == 5:
            v2m, v2p = 2, 1
        elif n8 == 3:
            v2m, v2p = 1, 2
        else:
            v2m, v2p = 1, 3 + self.geom(0.5)
        hm = [(2, v2m)]
        hp = [(2, v2p)] if n8 % 4 == 3 else []
        # q = 3 divides exactly one of n-1, n+1
        (hm if rnd.random() < 0.5 else hp).append((3, 1 + self.geom(1 / 3)))
        pos, cur = 0, 0.0
        while True:
            cur += rnd.expovariate(1.0)
            pos = bisect.bisect_left(self.H, cur, pos)
            if pos >= len(self.odd):
                break
            q = self.odd[pos]
            (hm if rnd.random() < 0.5 else hp).append((q, 1 + self.geom(1.0 / q)))
            cur = self.H[pos]
            pos += 1
        hm.sort()
        hp.sort()
        small = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
        if n8 in (3, 5):
            a = 2
        else:
            a = small[min(self.geom(0.5), len(small) - 1)]
        c = -1 if n8 % 4 == 3 else (2 if n8 == 5 else a)
        if c == -1 and n8 == 3:
            t1 = 1
        elif c == 2:
            t1 = 2
        else:
            t1 = 2 + self.geom(0.5)
        t2 = t1 + 1 + self.geom(0.5)

        def flags(hits, dead=False):
            return {str(q): (q == 2 or (not dead and rnd.random() >= 1.0 / q)) for q, _v in hits}

        keep_a = flags(hm)
        same_base = (c == -1 and t1 == 1) or (c == 2 and t1 == 2)
        rec = {"idx": idx, "bits": bits, "B": self.B, "n_mod_8": n8, "a": a, "c": c, "ts": [t1, t2],
               "hm": hm, "hp": hp, "keep_a": keep_a, "a2": 2 if a != 2 else 3, "keep_a2": flags(hm),
               "keep_norm": [keep_a if same_base else flags(hm), flags(hm)],
               "keep_torus": [flags(hp, dead=(c == -1 and t1 == 1)), flags(hp)],
               "norm_base2": [3 if same_base else 2, 2], "keep_norm2": [flags(hm), flags(hm)]}
        return n, rec


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261128
    table = sim.build_cost_table()
    V = sim.variants(table)
    extra = [("F1+V1", "", dict(skip_t1=True, two_bonus=1)), ("F1+V2", "", dict(skip_t1=True, second_base=True)),
             ("F1+V3", "", dict(skip_t1=True, torus_rounds=True)), ("F1+V4", "", dict(skip_t1=True, bonus5=8)),
             ("F1+V6a", "", dict(skip_t1=True, bound_mult=4.0)), ("F1+V6b", "", dict(skip_t1=True, bound_mult=0.25)),
             ("F1+V7", "", dict(skip_t1=True, two_bonus=1, second_base=True, torus_rounds=True, bonus5=8))]
    V = V + extra
    out = {}
    for bits in sim.BITS:
        rnd = random.Random(seed + bits)
        S = Sampler(bits, rnd)
        inputs = [S.sample(i) for i in range(N)]
        res = {}
        for name, _text, kw in V:
            cfg = pl.Cfg(name, **kw)
            cC, cP = [], []
            for n, rec in inputs:
                P = pl.make_plan(rec, cfg)
                cC.append(cm.cost_C(n, rec, P, cfg.bound_mult)[0])
                cP.append(cm.cost_P(P, bits, 128, cfg.bound_mult)[0])
            res[name] = {"C": cC, "P": cP}
        out[bits] = res
        print(f"{bits}: {N} synthetic inputs done", file=sys.stderr, flush=True)
    with open(os.path.join(HERE, "mc_results.json"), "w") as f:
        json.dump({"N": N, "seed": seed, "res": {str(b): out[b] for b in out}}, f)
    report(out, [v[0] for v in V], N)


def gain_se(base, var):
    """gain of the mean and its standard error (paired, delta method)"""
    n = len(base)
    mb = st.mean(base)
    d = [b - v for b, v in zip(base, var)]
    g = st.mean(d) / mb
    # ratio estimator: residuals d - g*b
    resid = [x - g * b for x, b in zip(d, base)]
    se = math.sqrt(sum(r * r for r in resid) / (n - 1) / n) / mb
    return g, se


def report(out, names, N):
    for model in ("C", "P"):
        print(f"== Monte-Carlo, model {model}, {N} synthetic inputs per size: mean | median | gain of the mean over V0 (+- one standard error)")
        print("| variant | " + " | ".join(f"{b}: mean | median | gain" for b in sim.BITS) + " |")
        print("|---|" + "---:|---:|---:|" * len(sim.BITS))
        for name in names:
            cells = []
            for b in sim.BITS:
                c = out[b][name][model]
                if name == "V0":
                    cells.append(f"{st.mean(c):.2f} | {st.median(c):.2f} | -")
                else:
                    g, se = gain_se(out[b]["V0"][model], c)
                    cells.append(f"{st.mean(c):.2f} | {st.median(c):.2f} | {g:+.1%} ±{se:.1%}")
            print(f"| {name} | " + " | ".join(cells) + " |")
        print()
        print(f"== the same, gains over the fixed baseline F1")
        print("| variant | " + " | ".join(f"{b}: gain over F1" for b in sim.BITS) + " |")
        print("|---|" + "---:|" * len(sim.BITS))
        for name in names:
            if not name.startswith("F1+"):
                continue
            cells = []
            for b in sim.BITS:
                g, se = gain_se(out[b]["F1"][model], out[b][name][model])
                cells.append(f"{g:+.1%} ±{se:.1%}")
            print(f"| {name} | " + " | ".join(cells) + " |")
        print()


if __name__ == "__main__":
    main()
