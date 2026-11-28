"""Verify the input hashes, strata and arithmetic certificates; print verified input digests."""
import argparse
from collections import Counter
import csv
from functools import cache
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

DIRECTORY = Path(__file__).resolve().parent
COUNTS = {512: 2, 768: 2, 1024: 6, 1536: 2, 2048: 6, 3072: 2, 4096: 6, 8192: 4, 16384: 2}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def verify_progression(cert, n, factor):
    bits, seed, offset = n.bit_length(), cert["seed"], cert["offset"]
    require(type(offset) is int and offset >= 0, "invalid progression offset")
    if seed == "grhprime-fixtures-v1":
        label = cert["source"].split("-")[1]
        domain = f"{seed}/{bits}/{label}"
        residue = {"phi8":1, "phi4":5, "s7":3}[label]
        stride = 8
    else:
        prefix, size, name, group, seq = seed.split("/")
        require(prefix == "corpus-v2" and int(size) == bits and int(seq) >= 0, "invalid search seed")
        mod8 = {"1mod8":1, "5mod8":5, "3mod4":3}[name]
        mod5 = {"plus":1, "minus":2}[group]
        stride = 40
        residue = next(i for i in range(stride) if i % 8 == mod8 and i % 5 == mod5)
        domain = seed
    stream = hashlib.shake_256(domain.encode()).digest((bits + 7) // 8)
    start = (int.from_bytes(stream, "big") | (3 << (bits-2))) // factor
    start += ((residue - 1) * pow(factor, -1, stride) - start) % stride
    require((start + stride*offset)*factor + 1 == n, "seed or offset fails to reconstruct input")


def verify(exe, sizes, available_only):
    def local(rel, subdir):
        path = Path(rel)
        require(len(path.parts) == 2 and path.parts[0] == subdir, f"invalid {subdir} path")
        return DIRECTORY / path

    @cache
    def arithmetic(*args):
        subprocess.run([exe, *map(str, args)], check=True, stdout=subprocess.DEVNULL)

    @cache
    def proof(rel):
        cert = json.loads(local(rel, "certs").read_bytes())
        seed = cert["seed"]
        kind = cert["type"]
        if kind == "root_power":
            m, e, a = cert["m"], cert["power"], cert["a"]
            require(type(m) is int and 3 <= m <= 16384 and type(e) is int and 1 <= e <= 16384,
                    f"invalid root or multiplicity in {rel}")
            arithmetic("root", m)
            q = (1 << m) - 1
            k = int(cert["k"], 16)
            require(k > 0, f"nonpositive cofactor in {rel}")
            factor = q**e
            n = k * factor + 1
            verify_progression(cert, n, factor)
            arithmetic("link", f"{n:x}", f"{q:x}", e, f"{a:x}")
        elif kind == "chain":
            require(seed == cert["args"][0], f"chain generation seed mismatch in {rel}")
            q = int(cert["leaf"], 16)
            require(2 <= q < 2**32 and all(q % d for d in range(2, math.isqrt(q) + 1)),
                    f"invalid leaf in {rel}")
            for hex_n, hex_q, decimal_a in reversed(cert["steps"]):
                n = int(hex_n, 16)
                require(q == int(hex_q, 16), f"unlinked factor in {rel}")
                arithmetic("link", hex_n, hex_q, 1, f"{int(decimal_a):x}")
                q = n
            hex_n, decimal_a = cert["top"]
            n = int(hex_n, 16)
            arithmetic("link", hex_n, f"{q:x}", 1, f"{int(decimal_a):x}")
        elif kind == "product":
            p_record, q_record = (proof(ref) for ref in cert["factors"])
            p, q = p_record[0], q_record[0]
            require(p_record[1] == q_record[1] == "prime" and p != q, f"invalid factors in {rel}")
            n = p*q
            require(2*p.bit_length() == 2*q.bit_length() == n.bit_length(), f"unbalanced {rel}")
            require(min(p, q) > 2**64 and n % 4 == 3 and math.gcd(p-1, q-1) == 2,
                    f"first-round rejection hypotheses fail in {rel}")
            require(all(n % d for d in range(3, 998, 2)) and math.isqrt(n)**2 != n
                    and math.isqrt(8*n+1)**2 != 8*n+1
                    and (n % 8 != 1 or math.isqrt(16*n+9)**2 != 16*n+9),
                    f"pre-screen rejects {rel}")
            arithmetic("rejects2", f"{n:x}")
            require(seed == "+".join((p_record[2], q_record[2])), f"factor seed mismatch in {rel}")
            return n, "composite", seed
        else:
            raise ValueError(f"unknown proof type in {rel}")
        return n, "prime", seed

    rows = list(csv.DictReader((DIRECTORY / "manifest.csv").open()))
    hashes = {}
    strata = Counter()
    seen = set()
    for row in rows:
        bits = int(row["bits"])
        require(bits in COUNTS, f"unexpected bit length {bits}")
        if bits not in sizes:
            continue
        name, cert = row["file"], row["certificate"]
        raw = local(name, "inputs").read_bytes()
        require(digest(raw) == row["sha256"] and digest(local(cert, "certs").read_bytes())
                == row["certificate_sha256"], f"digest mismatch for {name}")
        n, kind, seed = proof(cert)
        require(raw == f"0x{n:x}\n".encode() and n.bit_length() == bits, f"wrong value in {name}")
        require(n not in seen and name not in hashes, f"duplicate input {name}")
        require(n % 2 == 1 and n % 5, f"invalid residue in {name}")
        c = {1:"phi8", 5:"phi4", 3:"s7", 7:"s7"}[n % 8]
        j = 1 if n % 5 in (1, 4) else -1
        require((kind, seed, c, j) == (row["kind"], row["seed"], row["class"], int(row["jacobi5"])),
                f"incorrect manifest metadata for {name}")
        strata[bits, kind, c if kind == "prime" else "", j if kind == "prime" else 0] += 1
        seen.add(n)
        hashes[name] = digest(raw)
    def count(got, expected, label):
        if available_only and got < expected:
            print(f"pending {label}: {expected-got}", file=sys.stderr)
        else:
            require(got == expected, f"incorrect count for {label}: got {got}, need {expected}")

    for bits in sorted(sizes):
        for c in ("phi8", "phi4", "s7"):
            for j in (-1, 1):
                count(strata[bits, "prime", c, j], COUNTS[bits] // 2, f"{bits}/{c}/{j}")
        count(strata[bits, "composite", "", 0], 2, f"{bits}/composite")
    return hashes


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", help="comma-separated bit lengths", default=",".join(map(str, COUNTS)))
    parser.add_argument("--available-only", action="store_true",
                        help="report missing slots on stderr while checking every available proof")
    options = parser.parse_args()
    sizes = {int(b) for b in options.bits.split(",")}
    require(sizes and sizes.issubset(COUNTS), "unsupported bit lengths")
    with tempfile.TemporaryDirectory(dir=DIRECTORY) as tmp:
        exe = Path(tmp) / "proof"
        flags = subprocess.check_output(["pkg-config", "--cflags", "--libs", "gmp"], text=True).split()
        subprocess.run(["cc", "-O2", DIRECTORY/"proof.c", *flags, "-o", exe], check=True,
                       env={**os.environ, "TMPDIR":tmp})
        print(json.dumps(verify(exe, sizes, options.available_only), indent=2))
