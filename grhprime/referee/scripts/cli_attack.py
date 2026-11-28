#!/usr/bin/env python3
"""Adversarial CLI test suite for crate/target/release/grhprime."""
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

BIN = Path("crate/target/release/grhprime").resolve()
FIXTURES = Path("crate/bench/fixtures").resolve()
CORPUS = Path("crate/bench/corpus/inputs").resolve()

failures = []
findings = []
passed = 0

def run_cli(args, cwd=None):
    return subprocess.run(
        [str(BIN)] + args,
        capture_output=True,
        text=True,
        cwd=cwd,
        timeout=30,
    )

def check(cond, msg):
    global passed
    if cond:
        passed += 1
    else:
        failures.append(msg)
        print("FAIL:", msg)

def check_json(args, expect_verdict=None, expect_keys=None):
    p = run_cli(args)
    check(p.returncode == 0, f"expected rc=0 for {args}, got {p.returncode}, stderr={p.stderr!r}")
    check(p.stderr == "", f"expected empty stderr for {args}, got {p.stderr!r}")
    lines = p.stdout.splitlines()
    check(len(lines) == 1, f"expected 1 stdout line for {args}, got {len(lines)}: {p.stdout!r}")
    if not lines:
        return None
    obj = json.loads(lines[0])
    for k in ("verdict", "branch", "rounds_run", "bases", "false_pass_bound", "elapsed_ns", "cpu_ns"):
        check(k in obj, f"missing key {k} in {args}: {obj}")
    if expect_verdict is not None:
        check(obj["verdict"] == expect_verdict, f"{args}: expected verdict={expect_verdict}, got {obj}")
    if expect_keys:
        for k, v in expect_keys.items():
            check(obj.get(k) == v, f"{args}: expected {k}={v!r}, got {obj.get(k)!r} in {obj}")
    return obj

print("=== 1. Exact/edge/format inputs ===")
for text, verdict in [
    ("0", "composite"), ("-0", "composite"), ("+0", "composite"),
    ("1", "composite"), ("-1", "composite"), ("-7", "composite"),
    ("2", "prime"), ("+2", "prime"), ("0x2", "prime"), ("0X000002", "prime"),
    ("3", "prime"), ("4", "composite"), ("997", "prime"),
    ("  \t+0x3e5\n ", "prime"), # 997
    ("18446744073709551557", "prime"),      # 2^64 - 59
    ("18446744073709551615", "composite"),  # 2^64 - 1
    ("18446744073709551616", "composite"),  # 2^64
    ("18446744073709551617", "composite"),  # 2^64 + 1 (F6)
    ("18446744073709551629", "probable_prime"), # 2^64 + 13
    ("-18446744073709551629", "composite"),
]:
    check_json([text], expect_verdict=verdict)

print("=== 2. All methods on 1024-bit primes & composites ===")
for cls, exp_branch in [("phi8", "Phi8"), ("phi4", "Phi4"), ("s7", "S7")]:
    fpath = str(FIXTURES / f"1024-{cls}.txt")
    for method in ["best", "ours", "sqft3", "rqft", "mr7", "mr7-neon", "gmp24", "gmp31", "flint"]:
        obj = check_json(["--method", method, "--file", fpath], expect_verdict="probable_prime")
        if method in ("gmp24", "gmp31", "flint"):
            check(obj["false_pass_bound"] is None, f"{method} should have null bound: {obj}")
            check("bound_basis" not in obj, f"{method} should not have bound_basis: {obj}")
        elif method == "sqft3":
            check(obj.get("bound_fraction") == "16/331776", f"sqft3 bound_fraction: {obj}")
        elif method == "rqft":
            check(obj.get("bound_fraction") == "1/30840", f"rqft bound_fraction: {obj}")
        elif method == "ours":
            check(obj["branch"] == exp_branch, f"ours branch on {cls}: {obj}")
            check(obj.get("bound_basis") == "GRH", f"ours short bound_basis: {obj}")

print("=== 3. Check --method best metadata consistency on composites ===")
# Even composite > 2^64:
o_even = check_json(["--method", "best", "18446744073709551618"], expect_verdict="composite")
# Odd multiple of 3 > 2^64 (18446744073709551619 = 3 mod 8, divisible by 3 -> 18446744073709551619 % 3 = 1; +2 = 21 % 3 = 0):
# 2^64 + 5 = 18446744073709551621: 2^64 = 1 mod 3, so 2^64+5 = 6 = 0 mod 3, 5 mod 8!
o_mul3 = check_json(["--method", "best", "18446744073709551621"], expect_verdict="composite")
if o_even["selected_method"] != o_mul3["selected_method"]:
    findings.append(f"best selected_method asymmetry: even={o_even['selected_method']!r} (branch={o_even['branch']!r}) vs mul3={o_mul3['selected_method']!r} (branch={o_mul3['branch']!r})")

print("=== 4. Check --schedule gated on sqft3 / best(s7) / mr7-neon / rqft ===")
comp1024 = str(CORPUS / "1024-composite-0.txt")
for method in ["sqft3", "best", "mr7-neon", "mr7", "rqft", "ours"]:
    o_g = check_json(["--method", method, "--threads", "2", "--schedule", "gated", "--file", comp1024], expect_verdict="composite")
    o_e = check_json(["--method", method, "--threads", "2", "--schedule", "eager", "--file", comp1024], expect_verdict="composite")
    print(f"  1024-composite-0 k=2 {method:8s}: gated=(branch={o_g['branch']}, rounds={o_g['rounds_run']}, sel={o_g.get('selected_method')}) | eager=(branch={o_e['branch']}, rounds={o_e['rounds_run']}, sel={o_e.get('selected_method')})")
    if method == "sqft3" and o_g["rounds_run"] != 1:
        findings.append(f"sqft3 ignores --schedule gated with threads=2: ran {o_g['rounds_run']} rounds (expected 1 when MR2 fails)")
    if method == "best" and o_g.get("selected_method") == "sqft3" and o_g["rounds_run"] != 1:
        findings.append(f"best(sqft3) ignores --schedule gated with threads=2: ran {o_g['rounds_run']} rounds")

print("=== 5. Huge --threads clamping ===")
for method in ["ours", "sqft3", "rqft", "mr7-neon", "best", "miller"]:
    n_arg = "18446744073709551629"
    o = check_json(["--method", method, "--threads", "1000000", n_arg])
    check(o["verdict"] in ("prime", "probable_prime"), f"huge threads {method}: {o}")

print("=== 6. Invalid inputs & error exit code 2 ===")
for bad_args in [
    [],
    ["--threads", "0", "17"],
    ["--threads", "-1", "17"],
    ["--threads", "abc", "17"],
    ["--schedule", "fast", "17"],
    ["--bases", "medium", "17"],
    ["--kernel", "gmp", "17"],
    ["--method", "bpsw", "17"],
    ["--file"],
    ["--file", "/nonexistent_file_xyz_123"],
    ["--unknown", "17"],
    ["17", "19"],
    [""],
    ["   "],
    ["+"],
    ["-"],
    ["0x"],
    ["-0x"],
    ["0x1g"],
    ["12_34"],
    ["1e5"],
    ["--", "17"],
    ["-x"],
]:
    p = run_cli(bad_args)
    check(p.returncode == 2, f"expected rc=2 for {bad_args}, got {p.returncode}")
    check(p.stdout == "", f"expected empty stdout on error for {bad_args}, got {p.stdout!r}")
    check(p.stderr != "", f"expected non-empty stderr on error for {bad_args}")

print("=== 7. --file edge cases ===")
with tempfile.TemporaryDirectory() as td:
    p_empty = Path(td) / "empty.txt"
    p_empty.write_text("")
    r = run_cli(["--file", str(p_empty)])
    check(r.returncode == 2 and r.stdout == "", f"empty file: rc={r.returncode}")

    p_ws = Path(td) / "ws.txt"
    p_ws.write_text("\n\t  +0X1000000000000000d  \r\n")
    check_json(["--file", str(p_ws)], expect_verdict="probable_prime")

    p_dir = Path(td)
    r = run_cli(["--file", str(p_dir)])
    check(r.returncode == 2 and r.stdout == "", f"dir as file: rc={r.returncode}")

print("=== 8. grhprime bench from non-crate cwd ===")
with tempfile.TemporaryDirectory() as td:
    r = run_cli(["bench", "--bits", "512", "--out", str(Path(td) / "out")], cwd=td)
    if r.returncode != 0:
        findings.append(f"grhprime bench fails when cwd != crate root (rc={r.returncode}): {r.stderr.strip().splitlines()[-1] if r.stderr.strip() else ''}")

print("=== 9. --help / -h ===")
for flag in ["--help", "-h"]:
    r = run_cli([flag])
    check(r.returncode == 0 and "grhprime" in r.stdout, f"{flag}: rc={r.returncode}")

print(f"\nSUMMARY: passed={passed}, failures={len(failures)}, findings={len(findings)}")
for f in findings:
    print("FINDING:", f)
if failures:
    sys.exit(1)
