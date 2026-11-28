"""Build and record the candidate-calibration or final release from this checkout."""
import datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tomllib

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
os.chdir(ROOT)
stage, = sys.argv[1:]
assert stage in ("calibration", "final")
env = dict(os.environ)
for key in list(env):
    if key.startswith("CARGO_PROFILE_RELEASE_") or key in ("RUSTFLAGS","CARGO_ENCODED_RUSTFLAGS"):
        del env[key]
env.update(CARGO_BUILD_JOBS="1", LLVM_PARALLEL_LINK_JOBS="1", RAYON_NUM_THREADS="1",
           TMPDIR=str(ROOT/"target/local-tmp"), RUST_TEST_THREADS="1")
build = ["cargo", "build", "--release", "--offline", "--locked"]
def run(args, name, **extra):
    with (OUT/name).open("w") as f:
        subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,env=env|extra,check=True)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

run(build,stage+"-build.log")
exe = Path("target/release/grhprime")
profile = tomllib.loads(Path("Cargo.toml").read_text())["profile"]["release"]
assert profile == {"opt-level":3,"lto":"thin","codegen-units":1}
paths = [Path(x) for x in ("Cargo.toml","Cargo.lock",".cargo/config.toml","build.rs","native.c",
         "grh_bound.c","bench/results-2b2/single/dispatch.csv")]
paths += sorted(Path("src").rglob("*.rs"))
paths += sorted(Path("vendor/neon-kernel-r2/src").rglob("*.rs"))
data = dict(command=build, release_profile=profile, executable=str(exe), executable_sha256=sha(exe),
            utc=datetime.datetime.now(datetime.timezone.utc).isoformat(), load=os.getloadavg(),
            rustc=subprocess.check_output(["rustc","--version"],text=True).strip(),
            source_sha256={str(p):sha(p) for p in paths})
run(["cargo","build","-Z","unstable-options","--unit-graph","--bin","grhprime","--release","--offline","--locked"],
    stage+"-units.json",RUSTC_BOOTSTRAP="1")
for u in json.loads((OUT/(stage+"-units.json")).read_text())["units"]:
    if u["target"]["kind"] in (["bin"],["lib"]):
        assert u["profile"]["opt_level"] == "3" and u["profile"]["lto"]=="thin" and u["profile"]["codegen_units"]==1
if stage == "final":
    example = Path("target/release/examples/decision_campaign")
    data["example_build"] = build + ["--example", "decision_campaign"]
    run(data["example_build"], "final-example.log")
    data["example_sha256"] = sha(example)
    data["source_sha256"]["examples/decision_campaign.rs"] = sha(Path("examples/decision_campaign.rs"))
(OUT/(stage+".json")).write_text(json.dumps(data,indent=2)+"\n")
