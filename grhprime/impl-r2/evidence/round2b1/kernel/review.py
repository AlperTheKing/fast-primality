"""Replay the three external black-box test drivers against the integrated public API."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

here = Path(__file__).resolve().parent
root = here.parents[2]
p = argparse.ArgumentParser()
p.add_argument("profile", choices=("release", "checked"))
p.add_argument("--concurrent-only", action="store_true", help="run the separate four-worker sharing test")
p.add_argument("--extended", action="store_true", help="include the original large differential runs")
p.add_argument("--only", nargs="+", metavar="TEST", help="run selected named checks")
args = p.parse_args()
env = os.environ.copy()
other = env["PROJECT_JOBS"]
env.update(CARGO_TARGET_DIR=str(root / ("target/round2b1-checked" if args.profile == "checked" else "target")),
           TMPDIR=str(root / "target/round2b1-tmp"), CARGO_BUILD_JOBS="1", CARGO_PROFILE_RELEASE_CODEGEN_UNITS="1",
           CARGO_PROFILE_RELEASE_LTO="thin", CARGO_PROFILE_RELEASE_OPT_LEVEL="3",
           RUSTFLAGS="-C overflow-checks=on" if args.profile == "checked" else "")
Path(env["TMPDIR"]).mkdir(parents=True, exist_ok=True)
digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()

jobs = [
    ("small", "small-powers", ["2", "16", "10000", "20261127"]),
    ("medium", "negative-control", ["selftest", "2718", "10", "1"]),
    ("medium", "medium-random", ["main", "20261127", "10000", "1"]),
    ("medium", "large-random", ["large", "27182", "1000", "1"]),
    ("fuzz", "metamorphic", ["meta", "--seed", "4001", "--kmin","2","--kmax","16","--cases","100000"]),
    ("fuzz", "window-exhaustive", ["winexh", "--emax", "2048"]),
    ("medium", "medium-bound", ["bound","31415","0","1"]),
    ("medium", "medium-longexp", ["longexp","17320","0","1"]),
    ("medium", "medium-zero", ["zero","1","0","1"]),
    ("medium", "medium-huge", ["huge","16180","0","1"]),
    ("medium", "medium-full512", ["full512","14142","0","1"]),
    ("fuzz", "edge", ["edge"]),
    ("fuzz", "corpus", ["corpus","--dir","bench/corpus","--seed","9001","--maxbits","16384","--bases","20","--bases8192","5","--bases16384","2"]),
]
if args.extended:
    jobs.extend([
        ("small", "small-volume", ["2","8","300000","20261127"]),
        ("medium", "medium-volume", ["main","20261127","200001","1"]),
        ("medium", "large-volume", ["large","27182","2001","1"]),
        ("fuzz", "small-volume-fuzz", ["diff","--seed","1001","--kmin","2","--kmax","16","--cases","2000000"]),
        ("fuzz", "medium-volume-fuzz", ["diff","--seed","2001","--kmin","17","--kmax","64","--cases","200000","--lenprof","2","--full","10"]),
        ("fuzz", "large-volume-fuzz", ["diff","--seed","3001","--kmin","65","--kmax","300","--cases","10000","--lenprof","2","--full","5"]),
        ("fuzz", "generated-primes-small", ["euler","--seed","5001","--kmin","2","--kmax","16","--primes","20000","--bases","8"]),
        ("fuzz", "generated-primes-medium", ["euler","--seed","5002","--kmin","17","--kmax","64","--primes","300","--bases","16"]),
    ])
    for name, lo, hi, count, seed in [
        ("small",2,16,50000,8001),("medium",17,64,10000,8002),("large",65,300,1000,8003)
    ]:
        params = ["diff","--seed",str(seed),"--kmin",str(lo),"--kmax",str(hi),"--cases",str(count)]
        if lo > 16:
            params.extend(["--lenprof","2","--full","10" if lo == 17 else "5"])
        jobs.append(("fuzz","guard-malloc-"+name,params))
if args.concurrent_only:
    jobs = [("fuzz","shared-modulus",["conc","--threads","4","--tasks","200"])]
if args.only:
    missing = set(args.only) - {name for _, name, _ in jobs}
    if missing:
        p.error("unknown check: " + ", ".join(sorted(missing)))
    jobs = [job for job in jobs if job[1] in args.only]
built = {}
for suite, name, params in jobs:
    if (here / "PAUSE").exists():
        print("paused before next review job", flush=True)
        break
    pkg = here / "review" / suite
    binary = {"small":"bbpow", "medium":"harness_diff", "fuzz":"kfuzz"}[suite]
    logfile = here / f"review-{args.profile}-{name}.log"
    manifest = logfile.with_suffix(".json")
    fingerprint = {
        "driver": digest(Path(__file__)), "kernel": digest(root / "src/kernel.rs"),
        "vendor": digest(here / "vendor-sha256.csv"), "profile": args.profile,
        "release_profile": {"opt-level": 3, "lto": "thin", "codegen-units": 1, "overflow-checks": args.profile == "checked"},
        "inputs": {str(f.relative_to(pkg)):digest(f) for f in pkg.rglob("*") if f.is_file()},
    }
    if manifest.exists():
        prev = json.loads(manifest.read_text())
        if prev.get("returncode") == 0 and fingerprint == prev["fingerprint"] and digest(logfile) == prev["log_sha256"]:
            continue
    if suite not in built:
        cmd = ["cargo","build","--manifest-path",str((pkg/"Cargo.toml").relative_to(root)),"--bin",binary,"--release","--offline","--locked"]
        with (here / f"review-{args.profile}-{suite}-build.log").open("w") as log:
            subprocess.run(cmd, env=env, cwd=root, stdout=log, stderr=subprocess.STDOUT,check=True)
        built[suite] = Path(env["CARGO_TARGET_DIR"]) / "release" / binary
    command = [str(built[suite].relative_to(root)), *params]
    if suite == "fuzz" and name != "shared-modulus":
        command.extend(["--faillog",str(logfile.with_suffix(".fail").relative_to(root))])
    info = dict(fingerprint=fingerprint, command=command, binary_sha256=digest(built[suite]),
                start_unix=time.time(), start_load=os.getloadavg(), other_known_project_jobs=other)
    runenv = env.copy()
    if name.startswith("guard-malloc-"):
        extra = {"DYLD_INSERT_LIBRARIES":"/usr/lib/libgmalloc.dylib","MALLOC_STRICT_SIZE":"1"}
        runenv.update(extra)
        info["allocator_environment"] = extra
    with logfile.open("w") as log:
        result = subprocess.run(command, cwd=root, env=runenv, stdout=log, stderr=subprocess.STDOUT)
    info.update(returncode=result.returncode, end_unix=time.time(), end_load=os.getloadavg(), log_sha256=digest(logfile))
    manifest.write_text(json.dumps(info,indent=2)+"\n")
    print(name, result.returncode, flush=True)
    result.check_returncode()
