"""Compare the two multi-worker schedules on the four certified 4096-bit inputs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import statistics
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
BINARY = HERE.parent / 'target/release/grhprime'
CLASSES = ('phi8', 'phi4', 's7', 'semiprime')
SCHEDULES = ('gated', 'eager')
SEED = 20261127
REPS = 9
THREADS = 3


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    files = {c: HERE/'fixtures'/f'4096-{c}.txt' for c in CLASSES}
    verified = json.loads(subprocess.check_output(
        [sys.executable, '-B', HERE/'fixtures.py', '--work', args.out, '--bits', '4096'], text=True))
    order = random.Random(SEED)
    records = []
    start_load = os.getloadavg()
    with (args.out/'wall.csv').open('w', newline='') as stream:
        out = csv.writer(stream)
        out.writerow(('block','position','class','schedule','threads','elapsed_ns','rounds_run',
                      'load_1m','load_5m','load_15m'))
        for block in range(1, REPS+1):
            jobs = [(c,s) for c in CLASSES for s in SCHEDULES]
            order.shuffle(jobs)
            for pos,(c,s) in enumerate(jobs,1):
                load = os.getloadavg()
                raw = subprocess.check_output([BINARY,'--threads',str(THREADS),'--schedule',s,
                                              '--bases','short','--file',files[c]], text=True)
                result = json.loads(raw)
                if (result['verdict']=='composite') != (c=='semiprime'):
                    raise RuntimeError(f'unexpected decision on {c} with {s}')
                records.append((c,s,result['elapsed_ns'],load[0]))
                out.writerow((block,pos,c,s,THREADS,result['elapsed_ns'],result['rounds_run'],*load))
            stream.flush()
    with (args.out/'summary.csv').open('w', newline='') as stream:
        out = csv.writer(stream)
        out.writerow(('class','schedule','threads','count','minimum_elapsed_ns','median_elapsed_ns',
                      'minimum_load_1m','maximum_load_1m'))
        for c in CLASSES:
            for s in SCHEDULES:
                times = [t for cls,sched,t,_ in records if cls==c and sched==s]
                loads = [v for cls,sched,_,v in records if cls==c and sched==s]
                out.writerow((c,s,THREADS,len(times), min(times),statistics.median(times),
                              min(loads),max(loads)))
    manifest = dict(bits=4096,threads=THREADS,blocks=REPS,methods=['ours-short'],
                    schedules=SCHEDULES,seed=SEED,order='Python random.Random.shuffle per block',
                    python=sys.version.split()[0],witnesses='fresh operating-system words',
                    clock='CLI monotonic elapsed_ns after parsing, including worker startup/join',
                    executable_sha256=sha(BINARY),input_sha256=verified,
                    script_sha256=sha(Path(__file__)),utc_end_unix=time.time(),
                    start_load_1_5_15=start_load,end_load_1_5_15=os.getloadavg(),
                    guarantee='conditional on GRH, upper bound 0.000067759165',
                    raw_sha256=sha(args.out/'wall.csv'),summary_sha256=sha(args.out/'summary.csv'))
    (args.out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    main()
