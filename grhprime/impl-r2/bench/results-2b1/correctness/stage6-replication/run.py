"""Fixed fresh sample for the smallest original one-sided p-value."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tomllib
from datetime import datetime, timezone

dest = Path(__file__).resolve().parent
root = dest.parents[3]
os.chdir(root)
os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
from scipy.stats import binomtest

exe = Path('target/release/examples/decision_campaign')
source = Path('examples/decision_campaign.rs')
shutil.copyfile(source, dest/source.name)
request = ['replicate', 'target', '18544244232165345091', 'extremal', 'ours', 'short', 'neon',
           '1', 'gated', '2000000']
digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
now = lambda: datetime.now(timezone.utc).isoformat()
manifest = dest/'manifest.json'
if manifest.exists():
    raise SystemExit('replication already recorded')
data = dict(status='started', start=now(), start_load=os.getloadavg(),
            input_fields=request, command=[str(exe)], stage=6, reference_rate=0.25,
            hypothesis='one-sided excess, alpha=0.01', analysis='fixed 2000000 fresh decisions on one input, no interim tests',
            release_profile=tomllib.loads(Path('Cargo.toml').read_text())['profile']['release'],
            concurrent_project_jobs=json.loads(os.environ['GRH_CONCURRENT_JOBS']),
            source_sha256={str(p):digest(p) for p in [exe,source,Path(__file__).resolve().relative_to(root)]})
manifest.write_text(json.dumps(data, indent=2)+'\n')
run = subprocess.run([exe], input='\t'.join(request)+'\n', text=True, capture_output=True, check=True)
(dest/'result.tsv').write_text(run.stdout)
row = run.stdout.rstrip().split('\t')
assert len(row)==18 and row[9:11]==['2000000','S7']
counts = list(map(int, row[-1].split(',')))
entered, passed = counts[4:6]
ci = binomtest(passed, entered).proportion_ci(0.99)
data.update(status='complete', end=now(), end_load=os.getloadavg(), entered=entered, passed=passed,
            fraction=passed/entered, interval99=list(ci),
            p_one_sided=binomtest(passed, entered, 0.25, alternative='greater').pvalue,
            output_sha256=digest(dest/'result.tsv'))
manifest.write_text(json.dumps(data, indent=2)+'\n')
