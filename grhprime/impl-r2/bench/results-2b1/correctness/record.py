"""Execute one validation command and retain its exact invocation and exit status."""
from pathlib import Path
import datetime, hashlib, json, os, subprocess, sys
out = Path(__file__).resolve().parent
tag = sys.argv[1]
assert sys.argv[2] == "--"
cmd = sys.argv[3:]
stamp = lambda: datetime.datetime.now(datetime.timezone.utc).isoformat()
manifest = {"started": stamp(), "command": cmd, "load_before": os.getloadavg(),
            "other_project_jobs": json.loads(os.environ["GRH_CONCURRENT_JOBS"]),
            "environment": {k:os.environ[k] for k in ("RUST_TEST_THREADS","CARGO_BUILD_JOBS","CARGO_PROFILE_RELEASE_CODEGEN_UNITS","GRH_AUDIT_BITS") if k in os.environ},
            "input_sha256": {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in
                (Path("Cargo.lock"), Path("tests/verdicts.rs"), Path("src/lib.rs"),Path("src/kernel.rs"))}}
with (out/(tag+"-run.log")).open("w") as f:
    code = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT).returncode
manifest.update(ended=stamp(), load_after=os.getloadavg(), status=code)
(out/(tag+"-manifest.json")).write_text(json.dumps(manifest, indent=2)+"\n")
sys.exit(code)
