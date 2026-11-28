"""Identify the measured executable and its release configuration after the build."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tomllib

root = Path(__file__).resolve().parents[3]
os.chdir(root)
dest = Path('bench/results-2b1/build')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


profile = tomllib.loads(Path('Cargo.toml').read_text())['profile']['release']
executable = Path('target/release/grhprime')
assert profile == {'opt-level': 3, 'lto': 'thin', 'codegen-units': 1}
assert 'Finished `release` profile' in (dest / 'build.log').read_text()
production = [u for u in json.loads((dest/'units.json').read_text())['units']
              if u['target']['name'] in ('grhprime', 'neon_kernel')]
assert {u['target']['name'] for u in production} == {'grhprime', 'neon_kernel'}
for unit in production:
    effective = unit['profile']
    assert (effective['opt_level'], effective['lto'], effective['codegen_units']) == ('3', 'thin', 1)
record = dict(
    command=['cargo', 'build', '--release', '--offline', '--locked', '--verbose'],
    release_profile=profile, rustc=subprocess.check_output(['rustc', '-Vv'], text=True).strip(),
    cargo=subprocess.check_output(['cargo', '-V'], text=True).strip(),
    concurrent_project_jobs=json.loads(os.environ['GRH_CONCURRENT_JOBS']),
    executable=str(executable), executable_sha256=sha(executable), source_sha256={
        str(p): sha(p) for p in [Path('Cargo.toml'), Path('Cargo.lock'), Path('.cargo/config.toml'),
                                  dest/'build.log', dest/'units.json', dest/'run.sh', dest/'record.py']
    },
)
(dest/'manifest.json').write_text(json.dumps(record, indent=2)+'\n')
