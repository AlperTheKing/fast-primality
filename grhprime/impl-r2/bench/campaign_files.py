"""Capture the exact implementation, drivers and known job inventory of a run."""
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import os
import shutil
import sys
import tomllib

ROOT = Path.cwd()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def release_build(executable, record_file=None):
    """Validate the archived Cargo build record against the actual timing binary."""
    record_file = record_file or ROOT/'bench/results-2b1/build/manifest.json'
    record = json.loads(record_file.read_text())
    if sha(executable) != record['executable_sha256']:
        raise ValueError(f'{executable} differs from the recorded release build')
    profile = record['release_profile']
    configured = tomllib.loads((ROOT/'Cargo.toml').read_text())['profile']['release']
    if profile != configured or profile != {'opt-level': 3, 'lto': 'thin', 'codegen-units': 1}:
        raise ValueError('timing run requires the recorded root release profile')
    return dict(release_profile=profile, build_manifest_sha256=sha(record_file))


def inventory():
    # Only workloads controlled by this launcher must be idle during scalar runs.
    jobs = json.loads(os.environ.get('GRH_CONCURRENT_JOBS', 'null'))
    independent = json.loads(os.environ.get('GRH_INDEPENDENT_JOBS', 'null'))
    known = None if jobs is None or independent is None else list(dict.fromkeys(jobs + independent))
    return {'launcher_concurrent_project_jobs': jobs, 'independent_project_jobs': independent,
            'concurrent_project_jobs': known,
            'suspended_project_jobs': json.loads(os.environ.get('GRH_SUSPENDED_JOBS', '[]')),
            'inventory_source': 'Launcher declaration. A null inventory was not supplied.'}


def snapshot(dest, extra=(), build_files=None):
    paths = [*ROOT.glob('src/**/*.rs'), *ROOT.glob('*.c'), ROOT/'build.rs',
             ROOT/'Cargo.lock', ROOT/'Cargo.toml', ROOT/'.cargo/config.toml',
             ROOT/'bench/campaign_files.py', ROOT/'bench/campaign_2b1.py',
             ROOT/'bench/archive_v2.py', ROOT/'bench/corpus/verify.py', ROOT/'bench/corpus/proof.c',
             ROOT/'examples/sampling_cost.rs', *extra]
    build = ROOT/'bench/results-2b1/build'
    if build_files is not None:
        paths.extend(build_files)
    elif (build/'manifest.json').is_file():
        paths.extend(build/name for name in ('manifest.json', 'run.sh', 'record.py', 'units.json', 'build.log'))
    for manifest in ROOT.glob('vendor/*/Cargo.toml'):
        parent = manifest.parent
        paths.extend([manifest, *parent.glob('src/**/*.rs'), *parent.glob('build.rs'),
                      *parent.glob('*.c')])
    digests = {}
    for path in sorted(set(paths)):
        relative = path.relative_to(ROOT)
        copy = dest / 'scripts' / relative
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, copy)
        digest = sha(copy)
        if digest != sha(path):
            raise ValueError(f'source changed during capture: {relative}')
        digests[str(relative)] = digest
    return digests


if __name__ == '__main__':
    # Build and native proof writers are preserved with their historical runs.
    # A fresh replay supplies the full job inventory before downstream hashing.
    for argument in sys.argv[1:]:
        path = Path(argument)
        record = json.loads(path.read_bytes())
        record.update(inventory())
        if 'known_concurrent_project_jobs' in record:
            record['known_concurrent_project_jobs'] = record['concurrent_project_jobs']
        path.write_text(json.dumps(record, indent=2) + '\n')
