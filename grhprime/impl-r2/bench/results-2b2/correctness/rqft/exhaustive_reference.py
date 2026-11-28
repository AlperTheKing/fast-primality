"""Literal ring oracle for all pairs b,c over every odd n from 3 through 151."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REF = ROOT.parent / "notes/frobenius"
sys.path.insert(0, str(REF))
from rqft_ref import rqft_pair, format_result

digest = hashlib.sha256()
stages = Counter()
with (ROOT / "target/rqft-small-pairs.tsv").open("wb") as f:
    for n in range(3, 152, 2):
        for b in range(1, n):
            for c in range(1, n):
                result = rqft_pair(n, b, c, prescreen=False)
                stages[result["stage"]] += 1
                row = (format_result(result) + "\n").encode()
                digest.update(row)
                f.write(row)
assert sum(stages.values()) == 573800
(HERE / "exhaustive-reference.json").write_text(json.dumps(dict(
    odd_moduli=[3, 151], count_moduli=75, pairs=sum(stages.values()),
    stages=stages, fixture_sha256=digest.hexdigest(),
    rqft_ref_sha256=hashlib.sha256((REF / "rqft_ref.py").read_bytes()).hexdigest(),
), indent=2) + "\n")
