"""Generate deterministic reference fixtures for the production RQFT replay test."""
import collections
import hashlib
import json
import random
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REF = ROOT.parent / "notes/frobenius"
sys.path.insert(0, str(REF))
import rqft_ref as reference

SEED = 0x52514654326232
rng = random.Random(SEED)
rows = [json.loads(line) for line in (REF / "rqft_vectors.jsonl").read_text().splitlines()]
primes = sorted({int(row["n"]) for row in rows if row["n_is_prime"] and 64 < row["bits"] <= 128})
special = [row for row in rows if not row["n_is_prime"] and row["bits"] <= 136
           and row["stage"] in ("pass", "gcd", "step4", "step5") and int(row["n"]) > 2**64]
stages = collections.Counter()
final = collections.Counter()
draws = 0
kernel_inputs = 0
digest = hashlib.sha256()


def strong(n, base):
    d = n - 1
    s = (d & -d).bit_length() - 1
    value = pow(base, d >> s, n)
    if value == 1:
        return True
    for _ in range(s):
        if value == n - 1:
            return True
        value = value * value % n
    return False


def emit(f, *fields):
    line = (" ".join(map(str, fields)) + "\n").encode()
    f.write(line)
    digest.update(line)


with (ROOT / "target/rqft-replay.tsv").open("wb") as fixture:
    for row in rows:
        parts = [row["verdict"], row["stage"], row["j"]]
        for value in (row["w"], row["y"]):
            parts.extend(value or (None, None))
        emit(fixture, "pair", row["n"], row["b"], row["c"],
             *("-" if x is None else x for x in parts))
    for i in range(100000):
        p = rng.choice(primes)
        forced = None
        category = i % 12
        if category < 5:
            n = p
        elif category < 8:
            n = p * rng.choice((50021, 50023, 50033, 65537))
        elif category == 8:
            n = p * p
        elif category == 9:
            n = p * rng.choice((3, 163, 49999))
        elif category == 10:
            row = rng.choice(special)
            n = int(row["n"])
            forced = (int(row["b"]), int(row["c"]))
        else:
            n = rng.choice((5, 9, 19, 97, 169, 199, 211, 997, 49999, 50021, 65537))

        stream = []
        def pairs():
            j = 0
            while j < reference.BOUND:
                pair = forced if j == 0 and forced else (rng.randrange(1, n), rng.randrange(1, n))
                stream.extend(pair)
                yield pair
                j += 1

        v, stage, used, detail = reference.rqft(n, pairs())
        assert len(stream) == 2 * used
        j = detail["j"] if detail else None
        if v == "probable_prime":
            a = rng.randrange(1, n) if i % 43 else rng.choice((1, n - 1))
            stream.append(a)
            if not strong(n, a):
                v = "composite"
        emit(fixture, "decision", n, v, stage, j if j is not None else "-", used, *stream)
        stages[stage] += 1
        final[v] += 1
        draws += used
        kernel_inputs += n > 2**64 and stage in ("pass", "step3", "step4", "step5")
result = dict(seed=hex(SEED), vectors=len(rows), complete_decisions=sum(stages.values()),
              pair_draws=draws, rqft_stages=stages, combined_verdicts=final,
              complete_decisions_with_multilimb_ladder=kernel_inputs,
              fixture_sha256=digest.hexdigest(),
              inputs_sha256={f: hashlib.sha256((REF / f).read_bytes()).hexdigest()
                             for f in ("rqft_ref.py", "rqft_vectors.jsonl")})
(HERE / "reference.json").write_text(json.dumps(result, indent=2) + "\n")
