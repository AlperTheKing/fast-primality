#!/usr/bin/env python3
"""
Naive, literal re-implementation of the abstract Lemma C test (PROOF-v2.md, Section 5),
independent of lemmaC_abstract.c: S = prod Z/q^(b_i) written additively, tuples of ints.

For every configuration (q, w, b, v, j) with |S| * phi(q^j)^(w-1) <= WORK:
  * every element of S is inspected; every cyclic subgroup of order q^j is formed
    from every element of order q^j (deduplicated as a frozenset of its elements);
  * a subgroup is kept when its projection to every factor is injective
    (checked as: the projected set has q^j elements);
  * for every kept subgroup, every y in S is put through the lifted condition
    exactly as the note words it, and the accepted y are counted.

usage: lemmaC_abstract.py [WORK]      default 300000
"""
import sys
from itertools import product

WORK = int(sys.argv[1]) if len(sys.argv) > 1 else 300000


def smul(k, y, mods):
    return tuple((k * yi) % m for yi, m in zip(y, mods))


def lifted(y, q, j, v, mods, gamma, gens):
    zero = tuple(0 for _ in mods)
    # "An element with y^(q^v) != 1 is rejected."
    if smul(q ** v, y, mods) != zero:
        return False
    # "let l >= 0 be least with y^(q^(j+l)) = 1"
    l = 0
    while smul(q ** (j + l), y, mods) != zero:
        l += 1
    t = smul(q ** l, y, mods)
    # "Accept iff y^(q^l) in <g> and, when l >= 1, y^(q^l) generates <g>."
    if t not in gamma:
        return False
    if l >= 1 and t not in gens:
        return False
    return True


def main():
    total_cfg = total_pairs = bad = 0
    for q in (3, 5, 7):
        for w in (1, 2, 3):
            for b in product((1, 2, 3), repeat=w):
                mods = tuple(q ** bi for bi in b)
                size = 1
                for m in mods:
                    size *= m
                for v in (max(b), max(b) + 1):
                    for j in range(1, min(b) + 1):
                        phi = q ** j - q ** (j - 1)
                        if size * phi ** (w - 1) > WORK:
                            continue
                        elems = list(product(*[range(m) for m in mods]))
                        zero = tuple(0 for _ in mods)
                        # all cyclic subgroups of order q^j
                        subs = set()
                        for g in elems:
                            if smul(q ** j, g, mods) == zero and smul(q ** (j - 1), g, mods) != zero:
                                subs.add(frozenset(smul(k, g, mods) for k in range(q ** j)))
                        kept = []
                        for G in subs:
                            assert len(G) == q ** j
                            if all(len({x[i] for x in G}) == q ** j for i in range(w)):
                                kept.append(G)
                        bmin = min(b)
                        A = q ** j + phi * sum(q ** (w * l) for l in range(1, bmin - j + 1))
                        counts = set()
                        for G in kept:
                            # generators: elements whose multiples run through all of G
                            gens = {x for x in G if len({smul(k, x, mods) for k in range(q ** j)}) == q ** j}
                            c = sum(1 for y in elems if lifted(y, q, j, v, mods, G, gens))
                            counts.add(c)
                            if c != A:
                                bad += 1
                        ineq = A * q ** (j * (w - 1)) <= size
                        eq = A * q ** (j * (w - 1)) == size
                        if not ineq:
                            bad += 1
                        bb = tuple(list(b) + [0] * (3 - w))
                        print("q=%d w=%d b=(%d,%d,%d) v=%d j=%d |S|=%d Gamma=%d A=%d count[min,max]=[%d,%d] ineq=%s%s"
                              % (q, w, bb[0], bb[1], bb[2], v, j, size, len(kept), A,
                                 min(counts) if counts else -1, max(counts) if counts else -1,
                                 "ok" if ineq else "VIOLATED", "(=)" if eq else ""))
                        total_cfg += 1
                        total_pairs += len(kept)
    print("TOTAL configurations=%d (config,Gamma) pairs=%d failures=%d (WORK<=%d)" % (total_cfg, total_pairs, bad, WORK))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
