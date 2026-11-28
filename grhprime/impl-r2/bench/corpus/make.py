"""Assemble certified inputs from local archives and deterministic progression searches."""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
ARCHIVE = BENCH.parents[1] / "bench/vectors/raw"
TARGET = {512: 2, 768: 2, 1024: 6, 1536: 2, 2048: 6, 3072: 2, 4096: 6, 8192: 4, 16384: 2}
CLASSES = ("phi8", "phi4", "s7")
RESIDUES = dict(phi8=1, phi4=5, s7=3)
# Each pair gives an exponent m and a power e for F=(2^m-1)^e.
ROOTS = {
    256: [(61, 3), (89, 2), (107, 2)], 384: [(127, 2), (107, 2), (89, 3)],
    512: [(127, 3), (89, 4), (107, 3)], 768: [(607, 1), (521, 1), (127, 4)],
    1024: [(521, 1)] * 3, 1536: [(1279, 1), (607, 2), (521, 2)],
    2048: [(1279, 1)] * 3, 3072: [(2203, 1)] * 3,
    4096: [(2203, 1)] * 3, 8192: [(4253, 1)] * 3, 16384: [(9689, 1)] * 3,
}
FIELDS = ["file", "bits", "class", "jacobi5", "kind", "sha256", "seed", "certificate",
          "certificate_sha256"]


def classify(n):
    return "phi8" if n % 8 == 1 else "phi4" if n % 8 == 5 else "s7"


def sign(n):
    return 1 if n % 5 in (1, 4) else -1


def hexnum(n):
    return f"0x{n:x}"


def chain(path):
    lines = [line.split() for line in path.read_text().splitlines()]
    args = lines[0][3:]
    steps = [r[1:] for r in lines if r[0] == "STEP"]
    leaf, = [r[1] for r in lines if r[0] == "LEAF"]
    for i, row in enumerate(r for r in lines if r[0] == "TOP"):
        yield int(row[1], 16), dict(type="chain", leaf=leaf, steps=steps,
                                    top=row[1:], seed=args[0], args=args, top_index=i,
                                    source=path.stem)


def pool():
    choices = {}
    for path in sorted((BENCH / "fixtures").glob("*.txt")):
        if "semiprime" in path.name:
            continue
        n = int(path.read_text(), 0)
        if path.stem == "16384-phi4":
            value, proof = next(chain(BENCH / "chain/prime_16384_m5_0.txt"))
            assert value == n
        else:
            rec = json.loads(path.with_suffix(".json").read_text())
            proof = dict(type="root_power", m=rec["root_exponent"], power=rec["power"],
                         k=rec["k_hex"], a=rec["witness"], offset=rec["offset"],
                         seed="grhprime-fixtures-v1", source=path.stem)
        choices[n] = proof
    for pat in ("prime_*", "semi_*", "pow2_*", "p2p1_*"):
        for path in sorted(ARCHIVE.glob(pat + ".txt")):
            for n, cert in chain(path):
                choices.setdefault(n, cert)
    return choices


class SearchNeeded(Exception):
    pass


def search(exe, bits, c, j5, seq):
    name = {"phi8": "1mod8", "phi4": "5mod8", "s7": "3mod4"}[c]
    seed = f"corpus-v2/{bits}/{name}/{'plus' if j5 == 1 else 'minus'}/{seq}"
    m, power = ROOTS[bits][CLASSES.index(c)]
    q = (1 << m) - 1
    f = q**power
    raw = hashlib.shake_256(seed.encode()).digest((bits + 7) // 8)
    k = (int.from_bytes(raw, "big") | (3 << (bits - 2))) // f
    # Choose the first compatible residue mod 40. 21 is the top search's +1 class.
    r = next(i for i in range(40) if i % 8 == RESIDUES[c] and i % 5 == (1 if j5 == 1 else 2))
    k += ((r - 1) * pow(f, -1, 40) - k) % 40
    cache = HERE / "certs" / f"generated-{bits}-{c}-{j5}-{seq}.json"
    if cache.exists():
        cert = json.loads(cache.read_text())
        assert cert["seed"] == seed and int(cert["k"], 16) == k + 40 * cert["offset"]
        return f * int(cert["k"], 16) + 1, cert
    if exe is None:
        raise SearchNeeded(seed)
    offset = int(subprocess.check_output([exe, f"{q:x}", f"{f:x}", f"{k:x}"]))
    k += 40 * offset
    n = f * k + 1
    assert n.bit_length() == bits and classify(n) == c and sign(n) == j5
    cert = dict(type="root_power", m=m, power=power, k=f"{k:x}", a=2, offset=offset,
                seed=seed, source=cache.stem)
    print(f"{bits} {c} {j5:+d} sieve offset {offset}", flush=True)
    return n, cert


def write_text(path, value):
    if path.exists() and path.read_text() == value:
        return
    with tempfile.NamedTemporaryFile("w", dir=path.parent, prefix=".write-", delete=False) as out:
        out.write(value)
    Path(out.name).chmod(0o644)
    Path(out.name).replace(path)


def save(path, obj):
    write_text(path, json.dumps(obj, separators=(",", ":")) + "\n")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def proof_stem(n):
    raw = n.to_bytes((n.bit_length() + 7)//8, "big")
    return f"proof-{hashlib.sha256(raw).hexdigest()[:16]}"


def register(store, n, cert):
    if n in store:
        return store[n]
    if cert["source"].startswith("generated-"):
        stem = cert["source"]
    else:
        stem = proof_stem(n)
    rel = f"certs/{stem}.json"
    save(HERE / rel, cert)
    store[n] = rel
    return rel


def row(store, n, key, proof, kind):
    cert = register(store, n, proof)
    filename = f"inputs/{key}.txt"
    write_text(HERE / filename, hexnum(n) + "\n")
    return dict(file=filename, bits=n.bit_length(), **{"class": classify(n)}, jacobi5=sign(n),
                kind=kind, sha256=sha(HERE / filename), seed=proof["seed"], certificate=cert,
                certificate_sha256=sha(HERE / cert))


def select_composites(exe, choices, store, bits):
    if exe is None:
        recovered = []
        for i in range(2):
            key = f"{bits}-composite-{i}"
            input_file = HERE / "inputs" / f"{key}.txt"
            if input_file.is_file():
                n = int(input_file.read_text(), 0)
                path = HERE / "certs" / f"{proof_stem(n)}.json"
                if path.is_file():
                    recovered.append(row(store, n, key, json.loads(path.read_text()), "composite"))
        if len(recovered) == 2:
            return recovered
    half = bits // 2
    seq = 20
    while True:
        # Prefer existing corpus factors and favor different factors for the second input.
        candidates = [n for n in choices if n.bit_length() == half]
        candidates.sort(key=lambda n: n not in store)
        pairs = []
        for i, p in enumerate(candidates):
            for q in candidates[i+1:]:
                n = p*q
                if n.bit_length() != bits or n % 4 != 3 or math.gcd(p-1, q-1) != 2:
                    continue
                if math.isqrt(8*n + 1)**2 == 8*n + 1:
                    continue
                pairs.append((p, q))
        if len(pairs) >= 2:
            break
        c = ("phi8", "s7", "phi4", "s7")[seq % 4]
        n, cert = search(exe, half, c, 1 if seq % 3 else -1, seq)
        choices[n] = cert
        seq += 1
    used = set()
    rows = []
    for i in range(2):
        p, q = min(pairs, key=lambda pair: len(used.intersection(pair)))
        pairs.remove((p,q))
        used.update((p,q))
        factors = [register(store, z, choices[z]) for z in (p,q)]
        seed = "+".join(choices[z]["seed"] for z in (p,q))
        proof = dict(type="product", factors=factors, seed=seed, source=f"{bits}-product-{i}")
        rows.append(row(store, p*q, f"{bits}-composite-{i}", proof, "composite"))
    return rows


def publish(new_rows):
    # A directory lock stays valid across atomic manifest replacement.
    lock = os.open(HERE, os.O_RDONLY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX)
        path = HERE / "manifest.csv"
        rows = {}
        if path.exists():
            with path.open() as stream:
                rows = {r["file"]:r for r in csv.DictReader(stream)}
        for record in new_rows:
            rows[record["file"]] = record
        with tempfile.NamedTemporaryFile("w", dir=HERE, prefix=".manifest-", delete=False) as stream:
            writer = csv.DictWriter(stream, FIELDS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(sorted(rows.values(), key=lambda r:(int(r["bits"]), r["kind"] != "prime", r["file"])))
        Path(stream.name).chmod(0o644)
        Path(stream.name).replace(path)
    finally:
        os.close(lock)


def build(exe, sizes):
    archive = pool()
    for bits in sizes:
        choices = archive.copy()
        store = {}
        for c in CLASSES:
            for j5 in (1, -1):
                pool_ns = [n for n in choices if n.bit_length() == bits and classify(n) == c and sign(n) == j5]
                for i in range(TARGET[bits] // 2):
                    if i < len(pool_ns):
                        n = pool_ns[i]
                    else:
                        try:
                            n, cert = search(exe, bits, c, j5, i)
                        except SearchNeeded as err:
                            print(f"search pending: {err}", flush=True)
                            continue
                        choices[n] = cert
                    key = f"{bits}-{c}-{'plus' if j5 == 1 else 'minus'}-{i}"
                    publish([row(store, n, key, choices[n], "prime")])
        try:
            publish(select_composites(exe, choices, store, bits))
        except SearchNeeded as err:
            print(f"factor search pending: {err}", flush=True)
        print(f"{bits} processed", flush=True)


if __name__ == "__main__":
    (HERE / "inputs").mkdir(exist_ok=True)
    (HERE / "certs").mkdir(exist_ok=True)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", default=",".join(str(b) for b in TARGET))
    parser.add_argument("--cached-only", action="store_true", help="publish available inputs without starting new searches")
    opt = parser.parse_args()
    sizes = [int(b) for b in opt.bits.split(",")]
    if opt.cached_only:
        build(None, sizes)
    else:
        with tempfile.TemporaryDirectory(dir=HERE) as tmp:
            exe = Path(tmp) / "search"
            flags = subprocess.check_output(["pkg-config", "--cflags", "--libs", "gmp"], text=True).split()
            subprocess.run(["cc", "-O2", HERE / "search.c", *flags, "-o", exe],
                           check=True, env={**os.environ, "TMPDIR":tmp})
            build(exe, sizes)
