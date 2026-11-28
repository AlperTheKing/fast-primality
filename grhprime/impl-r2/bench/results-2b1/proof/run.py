#!/usr/bin/env python3
"""Run one deterministic or library proof, recording its input, binary, clocks and host load."""
import argparse
import csv
import datetime
import hashlib
import io
import json
import math
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / "bench"))
from campaign_files import release_build

p = argparse.ArgumentParser()
p.add_argument("bits", type=int, choices=[1024, 2048])
p.add_argument("method", choices=["miller", "flint"])
p.add_argument("workers", type=int, choices=[1, 4])
p.add_argument("--concurrent-jobs", required=True, help="other known concurrent jobs of this project")
args = p.parse_args()
if args.method == "flint" and args.workers != 1:
    p.error("the native library proof is the single-worker baseline")
if args.method == "miller" and args.bits == 2048 and args.workers != 4:
    p.error("the 2048-bit proof measurement uses four workers")

source = Path(f"bench/corpus/inputs/{args.bits}-s7-minus-0.txt")
native = Path("target/proof-baseline-2b1")
program = Path("target/release/grhprime")
compile_command = None
if args.method == "flint":
    flags = subprocess.check_output(["pkg-config", "--cflags", "--libs", "flint", "gmp"], text=True)
    compile_command = ["cc", "-O3", "-Wall", "-Wextra", "-Werror",
                       str((OUT / "proof_baseline.c").relative_to(ROOT)),
                       *shlex.split(flags), "-o", str(native)]
    subprocess.run(compile_command, check=True)
    program = native
    command = [str(program), str(source)]
else:
    command = [str(program), "--method", "miller", "--threads", str(args.workers), "--kernel", "neon",
               "--file", str(source)]

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

manifest_path = OUT / f"{args.bits}-{args.method}-k{args.workers}.json"
if manifest_path.exists():
    raise SystemExit(f"result already exists: {manifest_path.name}")
manifest = dict(
    started=now(), command=command, compile_command=compile_command,
    known_concurrent_project_jobs=args.concurrent_jobs,
    binary_sha256=sha(program), input_sha256=sha(source), driver_sha256=sha(__file__),
    baseline_source_sha256=sha(OUT / "proof_baseline.c"), load_before=os.getloadavg(),
)
manifest.update(release_build(program) if args.method == "miller" else {"release_profile": None})
manifest["compiler"] = "cargo build --release --offline --locked" if args.method == "miller" else "cc -O3"
manifest["driver"] = str(Path(__file__).relative_to(ROOT))
if args.method == "miller":
    manifest["cargo_manifest_sha256"] = sha("Cargo.toml")
    helper = OUT / "scripts" / "campaign_files.py"
    helper.parent.mkdir(exist_ok=True)
    shutil.copyfile(ROOT / "bench" / "campaign_files.py", helper)
    manifest["build_check_sha256"] = sha(helper)
manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
run = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
manifest.update(finished=now(), load_after=os.getloadavg(), status=run.returncode,
                stdout=run.stdout, stderr=run.stderr)
manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
run.check_returncode()
if args.method == "flint":
    [result] = csv.DictReader(io.StringIO(run.stdout))
    assert result["prime"] == "1" and result["bits"] == str(args.bits)
else:
    result = json.loads(run.stdout)
    assert result["verdict"] == "prime" and result["bound_basis"] == "GRH"
    # Independent sieve of all integers through the reported endpoint.
    cutoff = result["prime_base_limit"]
    sieve = bytearray([1]) * (cutoff + 1)
    sieve[:2] = b"\0\0"
    for prime in range(2, math.isqrt(cutoff) + 1):
        if sieve[prime]:
            start = prime * prime
            sieve[start::prime] = bytes((cutoff - start) // prime + 1)
    assert result["rounds_run"] == sum(sieve)
manifest["verified"] = result
manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
print(manifest_path.name, result, flush=True)
