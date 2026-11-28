"""Run from any directory. Set PROJECT_JOBS to the other known project jobs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import tomllib

out = Path(__file__).resolve().parent
root = out.parents[2]
parser = argparse.ArgumentParser()
parser.add_argument("profile", choices=["release", "checked"])
parser.add_argument("--first-batch", type=int, default=0)
parser.add_argument("--end-batch", type=int, default=20)
parser.add_argument("--random-only", action="store_true")
args = parser.parse_args()
assert 0 <= args.first_batch <= args.end_batch <= 20
env = os.environ.copy()
jobs = env["PROJECT_JOBS"]
profile = tomllib.loads((root / "Cargo.toml").read_text())["profile"]["release"]
assert profile == {"opt-level": 3, "lto": "thin", "codegen-units": 1}
env.update(
    TMPDIR=str(root / "target/round2b1-tmp"),
    CARGO_BUILD_JOBS="1", CARGO_PROFILE_RELEASE_CODEGEN_UNITS="1",
    CARGO_PROFILE_RELEASE_LTO="thin", CARGO_PROFILE_RELEASE_OPT_LEVEL="3",
    RUST_TEST_THREADS="1", RUSTFLAGS="-C overflow-checks=on" if args.profile == "checked" else "",
)
Path(env["TMPDIR"]).mkdir(parents=True, exist_ok=True)
if args.profile == "checked":
    env["CARGO_TARGET_DIR"] = str(root / "target/round2b1-checked")

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def check_pause():
    if (out / "PAUSE").exists():
        print("Paused before next job", flush=True)
        sys.exit(0)

check_pause()
command = ["cargo", "test", "--release", "--offline", "--locked", "--test", "kernel", "--no-run", "--message-format=json"]
build = subprocess.run(command, cwd=root, env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
(out / f"census-build-{args.profile}.jsonl").write_text(build.stdout)
build.check_returncode()
exe = None
for line in build.stdout.splitlines():
    if line.startswith("{"):
        event = json.loads(line)
        if event.get("target", {}).get("name") == "kernel" and event.get("executable"):
            exe = Path(event["executable"])
assert exe
source = root / "tests/kernel.rs"
snapshot = out / "integrated-kernel-test.rs"
shutil.copyfile(source, snapshot)
fingerprint = {
    "driver_sha256": digest(Path(__file__)), "kernel_sha256": digest(root / "src/kernel.rs"),
    "harness_sha256": digest(source), "vendored_hash_manifest_sha256": digest(out / "vendor-sha256.csv"),
    "gmp": subprocess.check_output(["pkg-config", "--modversion", "gmp"], text=True).strip(),
    "rustc": subprocess.check_output(["rustc", "--version"], text=True).strip(),
    "rustflags": env["RUSTFLAGS"], "profile": args.profile,
    "release_profile": {**profile, "overflow-checks": args.profile == "checked"},
    "cargo_manifest_sha256": digest(root / "Cargo.toml"), "executable_sha256": digest(exe),
}

def run(name, test, batch=None):
    check_pause()
    path = out / f"{args.profile}-{name}.json"
    if path.exists():
        old = json.loads(path.read_text())
        if old["returncode"] == 0 and old["fingerprint"] == fingerprint:
            print("verified prior completion", name, flush=True)
            return
    runenv = env.copy()
    if batch is not None:
        runenv["GRH_KERNEL_BATCH"] = str(batch)
    command = [str(exe.relative_to(root)), test, "--ignored", "--exact", "--nocapture", "--test-threads=1"]
    info = dict(fingerprint=fingerprint, executable_sha256=digest(exe), command=command, batch=batch,
                other_known_project_jobs=jobs, start_unix=time.time(), start_load=os.getloadavg())
    result = subprocess.run(command, cwd=root, env=runenv, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    info.update(returncode=result.returncode, end_unix=time.time(), end_load=os.getloadavg(), output=result.stdout)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(info, indent=2) + "\n")
    tmp.replace(path)
    print(args.profile, name, "exit", result.returncode, flush=True)
    result.check_returncode()
    assert "1 passed; 0 failed" in result.stdout

if not args.random_only:
    run("edge", "integrated_edge_matrix")
    run("large-full", "integrated_large_full_exponents")
for batch in range(args.first_batch, args.end_batch):
    run(f"batch-{batch:02d}", "integrated_random_census", batch)
