"""Run independent limb-level checks on an instrumented copy of the vendored arithmetic."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time

here = Path(__file__).resolve().parent
root = here.parents[2]
hooks = here / "review/private"
vendor = root / "vendor/neon-kernel-r2"
p = argparse.ArgumentParser()
p.add_argument("profile", choices=("release","checked"))
p.add_argument("--original-volumes", action="store_true")
args = p.parse_args()
mode = args.profile
scratch = root / "target" / ("round2b1-private-" + mode)
pkg = scratch / "instrumented"
env = os.environ.copy()
other = env["PROJECT_JOBS"]
env.update(CARGO_BUILD_JOBS="1", CARGO_TARGET_DIR=str(scratch / "target"),
           CARGO_PROFILE_RELEASE_CODEGEN_UNITS="1", CARGO_PROFILE_RELEASE_LTO="thin", CARGO_PROFILE_RELEASE_OPT_LEVEL="3",
           TMPDIR=str(root / "target/round2b1-tmp"), RUSTFLAGS="-C overflow-checks=on" if mode=="checked" else "")
digest = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()

def check_pause():
    if (here / "PAUSE").exists():
        print("paused before next private review job", flush=True)
        sys.exit(0)

check_pause()
def put(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists() or path.read_bytes() != data:
        path.write_bytes(data)

for path in (vendor/"src").glob("*.rs"):
    data = path.read_text()
    if path.name == "lib.rs":
        data += "\npub mod wbhooks;\n" + (hooks / "medium/lib-append.rs").read_text()
    if path.name == "small.rs":
        data += "\npub mod wbsmall;\n"
    if path.name == "medium.rs":
        data += "\n" + (hooks/"medium/medium-append.rs").read_text()
    put(pkg/"src"/path.name,data.encode())
for name, target in [
    ("small/wbsmall.rs","small/wbsmall.rs"),("small/wbhooks.rs","wbhooks.rs"),
    ("small/ffi.rs","wbhooks/ffi.rs"),("medium/main.rs","bin/private_medium.rs")
]:
    put(pkg/"src"/target,(hooks/name).read_bytes())
put(pkg/"src/common.rs",(here/"review/medium/src/common.rs").read_bytes())
put(pkg/"src/wbhooks/generate.rs",(here/"review/small/src/generate.rs").read_bytes())
put(pkg/"build.rs",(vendor/"build.rs").read_bytes())
put(pkg/"Cargo.lock",(vendor/"Cargo.lock").read_bytes())
put(pkg/"Cargo.toml",(vendor/"Cargo.toml").read_text().replace('name = "neon_kernel"','name = "neon_kernel"\ncrate-type = ["cdylib", "rlib"]').encode())
# The targeted driver calls distinct, public-API-only symbols in its black-box library.
bb = here / "review/small"
bb_manifest = scratch / "blackbox/Cargo.toml"
black_manifest = (bb/"Cargo.toml").read_text()
black_manifest = black_manifest.replace('"../../../../.."', json.dumps(str(root)))
black_manifest = black_manifest.replace('"../../../../../vendor/neon-kernel-r2"', json.dumps(str(vendor)))
put(bb_manifest, (black_manifest+'\n[lib]\ncrate-type = ["cdylib","rlib"]\n').encode())
for path in (bb/"src").glob("*.rs"):
    put(bb_manifest.parent/"src"/path.name,path.read_bytes())
put(bb_manifest.parent/"Cargo.lock",(bb/"Cargo.lock").read_bytes())

fingerprint = dict(driver=digest(Path(__file__)), private_sources=digest(hooks/"sha256.csv"),
                   public_sources=digest(here/"review/source-sha256.csv"), vendor=digest(here/"vendor-sha256.csv"),
                   kernel=digest(root/"src/kernel.rs"), rustflags=env["RUSTFLAGS"],
                   release_profile={"opt-level": 3, "lto": "thin", "codegen-units": 1, "overflow-checks": mode=="checked"})
def valid_exit(name, code, log):
    if name not in ("guard_pages", "guard_pages2"):
        return code == 0
    lines = log.read_text().splitlines()
    required = ["mode end-guard: no fault, ", "mode start-guard: no fault, "]
    if name == "guard_pages2":
        required.extend(["5358 calls so far, value failures 0", "10716 calls so far, value failures 0",
                         "violations of n <= rn < 2n: 0,"])
    return (code == 2 and len(lines) >= 2 and "one limb past" in lines[-2] and
            "in SELFTEST (expected fault)" in lines[-1] and
            all(any(marker in line for line in lines) for marker in required))

def run(name, command, *, input_file=None, binary_output=None):
    check_pause()
    log = here / f"private-{mode}-{name}.log"
    manifest = log.with_suffix(".json")
    command = list(map(str, command))
    if manifest.exists():
        prev = json.loads(manifest.read_text())
        prior_fingerprint = dict(fingerprint, driver=digest(here/"private-review-before-guard.py"))
        if (valid_exit(name,prev["returncode"],log) and prev["command"]==command
                and prev["fingerprint"] in [fingerprint, prior_fingerprint] and
                (name not in ("guard_pages","guard_pages2") or prev.get("passed"))
                and digest(log)==prev["log_sha256"] and (binary_output is None or binary_output.exists())):
            return
    info = dict(command=command,fingerprint=fingerprint,other_known_project_jobs=other,
                start_unix=time.time(),start_load=os.getloadavg())
    with log.open("wb") as stdout:
        stdin = input_file.open("rb") if input_file is not None else None
        binout = binary_output.open("wb") if binary_output is not None else None
        try:
            result = subprocess.run(command,env=env,cwd=root,stdin=stdin,stdout=binout or stdout,stderr=stdout)
        finally:
            if stdin: stdin.close()
            if binout: binout.close()
    passed = valid_exit(name, result.returncode, log)
    info.update(returncode=result.returncode, passed=passed, end_unix=time.time(), end_load=os.getloadavg(), log_sha256=digest(log))
    manifest.write_text(json.dumps(info,indent=2)+"\n")
    print(mode,name,result.returncode,flush=True)
    if not passed:
        raise RuntimeError(f"Review check failed: {name} (exit {result.returncode})")

build = ["cargo","build","--offline","--locked","--release"]
run("build",[*build,"--manifest-path",pkg/"Cargo.toml","--lib","--bin","private_medium"])
run("build-public",[*build,"--manifest-path",bb_manifest,"--lib"])
release = scratch/"target/release"
env.update(WB_LIB=str(release/"libneon_kernel.dylib"),BB_LIB=str(release/"libbbk.dylib"))
medium = release/"private_medium"
py = [sys.executable,"-B"]
run("small-targeted",[*py,hooks/"py/targeted.py"])
run("medium-layout",[medium,"layout"])
run("medium-probe",[medium,"probe"])
run("medium-karagmp",[medium,"karagmp",113,100000])
run("medium-kara",[medium,"kara",127,10000],binary_output=scratch/"kara.bin")
run("medium-kara-python",[*py,hooks/"py/check_kara.py"],input_file=scratch/"kara.bin")
run("medium-fields",[medium,"newdump",103,2000,scratch/"newdump.txt"])
run("medium-fields-python",[*py,hooks/"py/check_newdump.py",scratch/"newdump.txt"])
run("medium-mul1",[medium,"mul1",131,200000,scratch/"mul1.txt"])
run("medium-mul1-python",[*py,hooks/"py/check_samples.py","mul1",scratch/"mul1.txt"])
run("medium-ladders",[medium,"ladders",149,10000])
run("gmp-contract",[*py,hooks/"gmp/contract_tests.py"])
flags = shlex.split(subprocess.check_output(["pkg-config","--cflags","--libs","gmp"],text=True))
for name in ["guard_pages","guard_pages2"]:
    run("build-"+name,["cc","-O2",hooks/f"gmp/{name}.c",*flags,"-o",scratch/name])
    run(name,[scratch/name])
suffix = "ovf" if mode=="checked" else "release"
for file in [f"jobs_{suffix}.txt",f"jobs_pow_{suffix}.txt"]:
    for line in (hooks/"small"/file).read_text().splitlines():
        routine,k,count,seed = line.split()
        if not args.original_volumes:
            count=str(min(int(count),100000))
        run(f"small-{routine}-{k}-{count}",[*py,hooks/"py/check_batch.py",routine,k,count,seed,10000])
