"""Capture the exact implementation, drivers and known job inventory of a run."""
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import os
import shutil

ROOT = Path.cwd()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def inventory():
    # The sandbox cannot enumerate host processes. The orchestrator supplies its
    # known project jobs; the load reading also includes independent projects.
    jobs = os.environ.get('GRH_CONCURRENT_JOBS')
    return {'concurrent_project_jobs': json.loads(jobs) if jobs else None,
            'inventory_source': 'campaign launcher' if jobs else 'unspecified'}


def snapshot(dest, extra=()):
    paths = [*ROOT.glob('src/**/*.rs'), *ROOT.glob('*.c'), ROOT/'build.rs',
             ROOT/'Cargo.lock', ROOT/'Cargo.toml', ROOT/'.cargo/config.toml',
             ROOT/'bench/campaign_files.py', ROOT/'bench/campaign_2b1.py',
             ROOT/'bench/archive_v2.py', ROOT/'bench/corpus/verify.py', ROOT/'bench/corpus/proof.c',
             ROOT/'examples/sampling_cost.rs', *extra]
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
