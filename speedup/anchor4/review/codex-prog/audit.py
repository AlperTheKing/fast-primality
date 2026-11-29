"""Check native CLI output against PROOF.md, using Python integers throughout."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from math import prod
from pathlib import Path
import subprocess
import sys

from construction import check_parameters
from corpus import SIZES, bound, make_corpus, small_primes


def exponent(n, credit, ring, order, scalar):
    # For each row form the reciprocal probability bound as a single integer.
    # Taking the minimum before the one final log floor is exact.
    ell_minus_one = n.bit_length() - 1
    reciprocal = (credit**ring * order**scalar) ** 4
    # (Omega, omega): (numerator of alpha, denominator, tau), from Lemma 4.
    rows = {
        (2, 2): (2, 3, 1), (3, 1): (4, 3, 0), (3, 2): (2, 3, 0),
        (3, 3): (2, 5, 1), (4, 2): (10, 9, 1), (4, 3): (2, 3, 1),
        (4, 4): (2, 15, 1),
    }
    for (total, distinct), (num, den, tau) in rows.items():
        delta = max(0, num * ell_minus_one // den - tau)
        factor = (credit ** (distinct - 1) << delta) ** ring
        factor *= order ** ((total - 1) * scalar)
        reciprocal = min(reciprocal, factor)
    return reciprocal.bit_length() - 1


def sqft3_plan(k):
    reciprocal = 1
    rounds = 0
    while reciprocal < 1 << (k + 4):
        reciprocal *= 331776
        rounds += 1
    return rounds, reciprocal.bit_length() - 1 - 4


@cache
def eligible_primes(bits):
    return set(small_primes(bound(bits)))


def anchors(field, n, sign):
    factors = {}
    errors = []
    for term in ([] if field == "-" else field.split(".")):
        q, level = map(int, term.split("^"))
        if q in factors or q not in eligible_primes(n.bit_length()) or level < 1:
            errors.append(f"invalid anchor {term}")
        elif (n + sign) % (q**level):
            errors.append(f"{term} does not divide n{sign:+d}")
        factors[q] = q**level
    return factors, errors


def parse(line):
    body, why = line.split(" why=", 1)
    verdict, *tokens = body.split()
    fields = dict(token.split("=", 1) for token in tokens)
    published = fields.get("error<")
    error = None if published is None else int(published.removeprefix("2^-"))
    return verdict, fields, error, why


def load_corpus(path):
    if path is None:
        return list(make_corpus())
    cases = []
    for line in path.read_text().splitlines():
        n, kind, witness = line.split()
        cases.append((int(n), kind, int(witness)))
    return cases


def main():
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--corpus", type=Path, help="optional saved output of corpus.py")
    options.add_argument("--transcript", type=Path, help="write a new TSV of every native output line")
    args = options.parse_args()
    binary = Path(__file__).resolve().with_name("a4")
    cases = load_corpus(args.corpus)
    expected_strata = {(b, m, kind): num // 2 for b, np, nc in SIZES
                       for m in (1, 3) for kind, num in (("mr", np), ("composite", nc))}
    assert Counter((n.bit_length(), n % 4, kind) for n, kind, _ in cases) == expected_strata
    assert len({n for n, _, _ in cases}) == len(cases)
    inputs = "".join(f"{n}\n" for n, _, _ in cases)
    log = args.transcript.open("x") if args.transcript else None
    totals = Counter()
    distinct = defaultdict(set)
    problems = []
    reasons = Counter()
    print("k mode A4-PRP SQFT3-PRP A4-composite SQFT3-composite")
    for k in (64, 128, 256):
        for mode in ("default", "-S", "-J"):
            cmd = [str(binary), "-v", "-k", str(k)]
            if mode != "default":
                cmd.append(mode)
            result = subprocess.run(cmd, input=inputs, text=True, capture_output=True, check=True)
            local = Counter()
            for (n, kind, _), line in zip(cases, result.stdout.splitlines(), strict=True):
                if log:
                    print(k, mode, n, kind, line, sep="\t", file=log)
                verdict, f, published, why = parse(line)
                sa, errors = anchors(f["sa"], n, -1)
                ta, terror = anchors(f["ta"], n, +1)
                errors += terror
                order, plus = prod(sa.values()), prod(ta.values())
                odd = prod(v for side in (sa, ta) for q, v in side.items() if q != 2)
                credit = odd * ta.get(2, sa.get(2, 1))
                ring, scalar = int(f["ring"]), int(f["scalar"])
                fallback = int(f["fallback"])
                branch = "mr" if why.startswith("miller-rabin") else "sqft3" if fallback else "a4"
                active = branch == "a4" and f["D"] != "-"
                if int(f["bits"]) != n.bit_length():
                    errors.append("bit length")
                if 2 in ta and n % 4 != 3:
                    errors.append("torus 2 on wrong residue class")
                for field, expected in (("D", credit), ("dm", order), ("dp", plus)):
                    if f[field] == "-":
                        totals[f"{field} absent"] += 1
                    elif int(f[field]) != expected:
                        if branch == "a4":
                            errors.append(f"{field}={f[field]} != {expected}")
                        else:
                            totals[f"{field} inconsistent on fallback"] += 1
                if active:
                    if 2 not in sa or ring < 1 or scalar < 0 or fallback:
                        errors.append("invalid A4 plan")
                    expected_e = exponent(n, credit, ring, order, scalar)
                    distinct["A4 plan"].add(n)
                    totals["A4 accepts with torus 2" if 2 in ta else "A4 accepts with scalar 2"] += 1
                    totals["A4 chain " + f["chain"]] += 1
                elif branch == "sqft3":
                    rounds, expected_e = sqft3_plan(k)
                    if (ring, scalar) != (rounds, 0):
                        errors.append("SQFT3 rounds")
                    totals["fallback pre-chain" if f["dp"] == "0" else "fallback post-chain"] += 1
                elif branch == "mr":
                    expected_e = 2 * ((k + 1) // 2)
                else:
                    expected_e = None
                if published is not None:
                    totals[branch + " printed exponent"] += 1
                    if expected_e != published or published < k:
                        errors.append(f"reported e={published}, expected {expected_e}, target {k}")
                if (published is not None) != (verdict == "probable-prime"):
                    errors.append("missing or unexpected exponent")
                if (verdict == "probable-prime") != (kind == "mr"):
                    errors.append("verdict differs from input classification")
                if f["a"] != "0":
                    torus = f["chain"] in ("ring", "scalar+torus") or bool(ta)
                    errors.extend(check_parameters(n, int(f["a"]), int(f["c"]), int(f["t"]), torus=torus))
                    totals["a,c compared"] += 1
                    if int(f["t"]) or torus:
                        totals["t compared"] += 1
                    if active and torus:
                        totals["constructed a,c,t triples"] += 1
                        distinct["constructed a,c,t"].add(n)
                if errors:
                    problems.append((k, mode, n, errors))
                local[branch, verdict] += 1
                totals["lines"] += 1
                totals["anchor entries checked"] += len(sa) + len(ta)
                if verdict == "composite":
                    reasons[why] += 1
            print(k, mode, *(local[b, v] for v in ("probable-prime", "composite") for b in ("a4", "sqft3")), flush=True)
    if log:
        log.close()
    print("counts", dict(sorted(totals.items())))
    print("distinct", {label: len(ns) for label, ns in distinct.items()})
    print("rejection reasons", dict(reasons))
    print("failed lines", len(problems))
    for problem in problems:
        print(*problem)
    return bool(problems or len(distinct["A4 plan"]) < 500 or len(distinct["constructed a,c,t"]) < 50)


if __name__ == "__main__":
    sys.exit(main())
