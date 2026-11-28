"""Resume production vector decisions on the pinned release profile, one cell at a time."""
import argparse
import csv
import json
import os
from pathlib import Path
import select
import signal
import subprocess
import sys
import tomllib
from campaign import HEADER, OUT, VECTORS, digest, now, vector_jobs


def load_done():
    done = set()
    for path in OUT.glob('*.tsv'):
        if path.stem == 'extremal':
            continue
        with path.open() as stream:
            for row in csv.DictReader(stream, delimiter='\t'):
                if row['key'] in done or row['passed_stages'] is None:
                    raise ValueError(f'invalid checkpoint in {path.name}: {row["key"]}')
                done.add(row['key'])
    return done


def jobs(phase, workers):
    if phase == 'regression':
        # Cover each requested method early. Subsequent full scans skip these keys.
        prime = next(vector_jobs('regression', workers), None)
        if prime is None:
            raise ValueError('use one worker for the first regression pass')
        yield from (j for j in vector_jobs('primes', workers) if j[1] == prime[1]
                    and (j[5], j[6]) == ('short', 'neon'))
        yield prime
    else:
        yield from vector_jobs(phase, workers)


def run(phase, workers, prebuilt_sha):
    profile = tomllib.loads(Path('Cargo.toml').read_text())['profile']['release']
    assert profile == {'opt-level':3, 'lto':'thin', 'codegen-units':1}
    # Reproduce the effective settings even if the calling shell has Cargo overrides.
    env = {k:v for k,v in os.environ.items() if not k.startswith('CARGO_PROFILE_RELEASE_')}
    env.update(RUSTFLAGS='', CARGO_ENCODED_RUSTFLAGS='', CARGO_BUILD_JOBS='1')
    build = ['cargo','build','--release','--offline','--locked','--example','decision_campaign']
    binary = Path('target/release/examples/decision_campaign')
    if prebuilt_sha:
        if digest(binary) != prebuilt_sha:
            raise ValueError('release example does not match the supplied build digest')
    else:
        subprocess.run(build, env=env, check=True)
    scripts = [Path(__file__).resolve().relative_to(Path.cwd()), OUT.relative_to(Path.cwd())/'campaign.py',
               Path('Cargo.toml'), Path('Cargo.lock'), Path('examples/decision_campaign.rs'),
               *sorted(VECTORS.glob('*.jsonl'))]
    identity = {str(p):digest(p) for p in [binary,*scripts]}
    pause = OUT/'pause'
    suspend = OUT/'suspend'
    tag = f'vectors-{phase}-k{workers}'
    manifest, rows = OUT/(tag+'-manifest.json'), OUT/(tag+'.tsv')
    data = json.loads(manifest.read_text()) if manifest.exists() else {
        'release_profile':profile, 'sessions':[], 'sha256':identity, 'reproduction_build_command':build,
        'build_environment':{'RUSTFLAGS':'','CARGO_ENCODED_RUSTFLAGS':'','CARGO_BUILD_JOBS':'1',
                             'CARGO_PROFILE_RELEASE_overrides':[]}}
    if data['sha256'] != identity:
        raise ValueError('build or inputs changed since checkpoint')
    done = load_done()
    inventory = json.loads(os.environ['GRH_CONCURRENT_JOBS'])
    session = dict(start=now(), load_before=os.getloadavg(), known_concurrent_project_jobs=inventory,
                   prebuilt_sha256=prebuilt_sha,
                   command=['python3','-B',str(scripts[0]),*sys.argv[1:]], completed_rows=0)
    data['sessions'].append(session)
    def save(status):
        data['status'] = status
        tmp = manifest.with_suffix('.tmp')
        tmp.write_text(json.dumps(data,indent=2)+'\n')
        tmp.replace(manifest)
    save('running')
    status = 'failed'
    proc = subprocess.Popen([binary], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    session['child_pid'] = proc.pid
    def wait_if_suspended(key):
        if not suspend.exists():
            return
        proc.send_signal(signal.SIGSTOP)
        # waitpid confirms this owned child has actually stopped before advertising isolation.
        _, state = os.waitpid(proc.pid, os.WUNTRACED)
        if not os.WIFSTOPPED(state):
            raise RuntimeError('worker exited while being suspended')
        fifo = Path('target')/f'{tag}-resume-{os.getpid()}.fifo'
        os.mkfifo(fifo, 0o600)
        gap = dict(begin=now(), key=key, resume_fifo=str(fifo))
        session.setdefault('suspensions', []).append(gap)
        save('suspended')
        # A blocking read keeps the launcher asleep for the entire isolated campaign.
        # Remove the marker, then write a line to the recorded pipe to release this launch.
        try:
            while suspend.exists():
                with fifo.open() as gate:
                    gate.readline()
        finally:
            fifo.unlink()
        proc.send_signal(signal.SIGCONT)
        gap['end'] = now()
        save('running')
    try:
        with rows.open('a', buffering=1) as f:
            if f.tell() == 0:
                f.write('\t'.join(HEADER)+'\n')
            for job in jobs(phase, workers):
                if job[0] in done:
                    continue
                wait_if_suspended(job[0])
                if pause.exists():
                    status='paused'
                    break
                proc.stdin.write('\t'.join(map(str,job))+'\n')
                proc.stdin.flush()
                while not select.select([proc.stdout],[],[],1)[0]:
                    wait_if_suspended(job[0])
                    if pause.exists():
                        # Only the direct child owned by this launch is terminated.
                        session['interrupted_key']=job[0]
                        status='paused'
                        return
                response=proc.stdout.readline()
                row=dict(zip(HEADER,response.rstrip('\n').split('\t'),strict=True))
                assert row['key']==job[0] and int(row['decisions'])==job[-1]
                f.write(response)
                session['completed_rows']+=1
                if row['kind']=='prime' and int(row['composite']):
                    raise ValueError('rejected certified prime '+job[0])
            else:
                status='complete'
    finally:
        if proc.poll() is None:
            if status=='complete':
                proc.stdin.close()
            else:
                proc.terminate()
        code=proc.wait()
        if status=='complete' and code:
            status='failed'
        session.update(end=now(),load_after=os.getloadavg())
        save(status)
    if status=='failed':
        raise ValueError('vector runner failed')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('phase',choices=['regression','composites','primes','proofs'])
    parser.add_argument('--workers',type=int,choices=[1,3],required=True)
    parser.add_argument('--prebuilt-sha',help='use this verified release example without invoking Cargo')
    args=parser.parse_args()
    run(args.phase,args.workers,args.prebuilt_sha)
