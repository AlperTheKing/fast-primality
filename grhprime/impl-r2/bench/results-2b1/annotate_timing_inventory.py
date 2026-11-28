"""Rebuild corrected timing manifests from their original bytes and frozen sibling activity."""
import hashlib
import json
from pathlib import Path
from sibling_inventory import identify_sibling_activity

DEST = Path(__file__).resolve().parent
ORIGINALS = DEST / 'as-recorded-timing'
BUILD = DEST / 'build/manifest.json'
SCALAR = DEST / 'single/manifest.json'

# Recorded before annotating. Build files did not record start/end fields.
# These log timestamps describe output coverage, not the precise lifetime of a process.
LOG_TIMES = {
    'build': ('2026-11-27T15:23:05.792395Z', '2026-11-27T15:30:50.906296Z',
              'First build.log creation through the last example.log write for the build/test script.'),
    'profile-check': ('2026-11-27T15:15:20.060784Z', '2026-11-27T15:15:20.457570Z',
                      'First to last preserved compiler output. Final interruption time unknown.'),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def original(path):
    copy = ORIGINALS / path.relative_to(DEST)
    if not copy.exists():
        raw = path.read_bytes()
        assert 'as_recorded_manifest' not in json.loads(raw)
        copy.parent.mkdir(parents=True, exist_ok=True)
        copy.write_bytes(raw)
    return copy


def annotate(path):
    copy = original(path)
    doc = json.loads(copy.read_bytes())
    owner = doc.get('concurrent_project_jobs', doc.get('known_concurrent_project_jobs', []))
    if isinstance(owner, str):
        owner = [] if owner.strip().casefold() in ('none', 'none.') else [owner]
    if path.parent.name in LOG_TIMES:
        begin, end, basis = LOG_TIMES[path.parent.name]
        doc['inventory_time_basis'] = basis
    else:
        begin = doc.get('start_utc') or doc['started']
        end = doc.get('end_utc') or doc['finished']
    doc.update(identify_sibling_activity([(begin, end)]))
    doc['launcher_concurrent_project_jobs'] = owner
    doc['concurrent_project_jobs'] = list(dict.fromkeys(owner + doc['independent_project_jobs']))
    if 'known_concurrent_project_jobs' in doc:
        doc['known_concurrent_project_jobs'] = doc['concurrent_project_jobs']
    doc['inventory_source'] = 'Original launcher inventory and retrospective overlap with frozen sibling logs.'
    doc['as_recorded_manifest'] = str(copy.relative_to(DEST))
    doc['as_recorded_manifest_sha256'] = sha(copy)
    if 'build_manifest_sha256' in doc:
        assert doc['build_manifest_sha256'] == sha(original(BUILD))
        doc['build_manifest_sha256'] = sha(BUILD)
    if path == SCALAR:
        for bits, entry in doc['completed_shards'].items():
            shard = SCALAR.parent / f'bits-{bits}/manifest.json'
            assert entry['manifest_sha256'] == sha(original(shard))
            entry['manifest_sha256'] = sha(shard)
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(doc, indent=2) + '\n')
    tmp.replace(path)


if __name__ == '__main__':
    paths = [BUILD, DEST / 'profile-check/manifest.json', DEST / 'sampling/manifest.json',
             *sorted((DEST / 'proof').glob('*-k*.json')), DEST / 'threads/manifest.json',
             *sorted(SCALAR.parent.glob('bits-*/manifest.json')), SCALAR]
    for path in paths:
        annotate(path)
    print(f'{len(paths)} timing and build manifests annotated.')
