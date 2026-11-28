"""Replay both original base counts per certified prime using the public kernel API."""
import argparse
import csv
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

out = Path(__file__).resolve().parent
kernel = out.parent
root = kernel.parents[2]
manifest = root / "bench/corpus/manifest.csv"
parser = argparse.ArgumentParser()
parser.add_argument("--seed", type=int, choices=(9001, 9002))
args = parser.parse_args()
jobs = os.environ["PROJECT_JOBS"]
profile = {"opt-level": 3, "lto": "thin", "codegen-units": 1, "overflow-checks": False}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

env = dict(os.environ, TMPDIR=str(root/"target/round2b1-tmp"), CARGO_TARGET_DIR=str(root/"target"),
           CARGO_BUILD_JOBS="1", CARGO_PROFILE_RELEASE_CODEGEN_UNITS="1", CARGO_PROFILE_RELEASE_LTO="thin",
           CARGO_PROFILE_RELEASE_OPT_LEVEL="3", RUSTFLAGS="", RAYON_NUM_THREADS="1", RUSTC_WORKER_THREADS="1")
build = ["cargo", "build", "--manifest-path", "evidence/round2b1/kernel/review/fuzz/Cargo.toml",
         "--release", "--locked", "--offline", "--bin", "kfuzz"]
subprocess.run(build, env=env, cwd=root, check=True)
exe = root / "target/release/kfuzz"
locks = root / "target/round2b1-corpus-locks"
locks.mkdir(exist_ok=True)
inputs = {str(p.relative_to(root)): sha(p) for p in [Path(__file__), manifest,
          kernel/"review/fuzz/src/bin/kfuzz.rs", kernel/"review/source-sha256.csv", root/"Cargo.toml"]}
fingerprint = dict(build=build, release_profile=profile, executable_sha256=sha(exe), source_sha256=inputs)
with manifest.open() as f:
    rows = [r for r in csv.DictReader(f) if r["kind"] == "prime"]
assert len(rows) == 96
for seed in ([args.seed] if args.seed else [9001, 9002]):
    for row in rows:
        if (kernel / "PAUSE").exists():
            raise SystemExit("Paused before the next prime")
        bits = int(row["bits"])
        count = 2000 if bits <= 4096 else 200 if bits == 8192 else 20
        count *= 9 if seed == 9002 else 1
        tag = str(seed) + "-" + Path(row["file"]).stem
        record = out / (tag + ".json")
        with (locks/tag).open("a") as lease:
            try:
                fcntl.flock(lease, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                continue
            if record.exists():
                old = json.loads(record.read_text())
                if (old["fingerprint"] == fingerprint and old["passed"] and
                        old["input_sha256"] == row["sha256"] and old["pairs"] == count):
                    continue
            assert sha(manifest.parent/row["file"]) == row["sha256"]
            flag = "--bases" if bits <= 4096 else "--bases8192" if bits == 8192 else "--bases16384"
            argv = [str(exe.relative_to(root)), "corpus", "--dir", "bench/corpus", "--seed", str(seed),
                    "--minbits", str(bits), "--maxbits", str(bits), "--only", row["file"], flag, str(count),
                    "--faillog", str((out/"failures.txt").relative_to(root))]
            info = dict(fingerprint=fingerprint, release_profile=profile, command=argv, seed=seed,
                        bits=bits, prime=row["file"], input_sha256=row["sha256"], pairs=count,
                        start_unix=time.time(), start_load=os.getloadavg(), other_known_project_jobs=jobs)
            result = subprocess.run(argv, cwd=root, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            expected = rf"^corpus done unix \d+: 1 primes, {count} Euler checks, {count} Fermat checks, failures 0$"
            passed = result.returncode == 0 and "RESULT corpus OK" in result.stdout and bool(re.search(expected, result.stdout, re.M))
            info.update(returncode=result.returncode, end_unix=time.time(), end_load=os.getloadavg(),
                        output=result.stdout, passed=passed)
            tmp = record.with_suffix(".tmp")
            tmp.write_text(json.dumps(info, indent=2) + "\n")
            tmp.replace(record)
            if not passed:
                raise RuntimeError(f"Certified-prime identity replay failed for {tag}")
            print(tag, count, flush=True)
