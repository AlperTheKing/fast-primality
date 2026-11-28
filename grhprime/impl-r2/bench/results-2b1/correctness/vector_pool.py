"""Run outstanding composite and probabilistic prime configurations within a shared lane budget."""
import argparse
from collections import deque
import csv
import ctypes
import ctypes.util
import fcntl
import json
import os
from pathlib import Path
import select
import subprocess
import sys
import tomllib

from campaign import HEADER, OUT, VECTORS, digest, now, records, vector_jobs
from vectors import load_done

BINARY = Path('target/release/examples/decision_campaign')
MANIFEST = OUT/'vectors-matrix-manifest.json'
CAP = OUT/'matrix-allocation.json'


def width(job):
    _, _, value, _, method, _, _, workers, schedule, _ = job
    # try_check returns directly from these native calls, before Rust worker dispatch.
    if method in ('flint', 'gmp24', 'gmp31'):
        return 1
    # A gated octic decision has only two remaining powers after the serial anchor.
    if method == 'ours' and schedule == 'gated' and int(value[-1], 16) % 8 == 1:
        return min(2, workers)
    return workers


def verify_row(job, raw):
    fields = raw.rstrip('\n').split('\t')
    r = dict(zip(HEADER, fields, strict=True))
    assert raw.endswith('\n') and r['key'] == job[0] and r['id'] == job[1]
    assert r['kind'] == job[3] and r['method'] == job[4] and r['law'] == job[5]
    assert r['kernel'] == job[6] and int(r['workers']) == job[7] and r['schedule'] == job[8]
    n, composite, prime, probable = (int(r[k]) for k in ['decisions','composite','prime','probable'])
    assert n == job[9] and n == composite + prime + probable
    return composite if r['kind'] == 'prime' else n - composite


def run(expected_digest):
    if digest(BINARY) != expected_digest:
        raise ValueError('release example digest changed')
    flint = ctypes.CDLL(ctypes.util.find_library('flint'))
    if flint.flint_get_num_threads() != 1:
        raise ValueError('native library thread setting exceeds one')
    profile = tomllib.loads(Path('Cargo.toml').read_text())['profile']['release']
    assert profile == {'lto':'thin','opt-level':3,'codegen-units':1}
    paths=[BINARY,Path('Cargo.toml'),Path('Cargo.lock'),Path('examples/decision_campaign.rs'),
           *[OUT/p for p in ['campaign.py','vectors.py','vector_pool.py']],*sorted(VECTORS.glob('*.jsonl'))]
    identity={os.path.relpath(p):digest(p) for p in paths}
    data = json.loads(MANIFEST.read_text()) if MANIFEST.exists() else dict(
        release_profile=profile, sha256=identity, sessions=[], disagreements=[],
        flint_threads_on_startup=1,
        reproduction_build_command=['cargo','build','--release','--offline','--locked','--example','decision_campaign'])
    if data['sha256'] != identity:
        raise ValueError('matrix source or binary identity changed')
    rows_path = OUT/'vectors-matrix.tsv'
    with rows_path.open('a',buffering=1) as stream:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if stream.tell() == 0:
            stream.write('\t'.join(HEADER)+'\n')
        done = load_done()
        sizes={record:bits for record,_,_,bits,_ in records()}
        expected = [*vector_jobs('composites',None), *vector_jobs('primes',None)]
        # These 24 independent proofs use the last available single lane as the
        # larger three-lane configurations drain. Each is a real matrix key.
        first_proofs = [j for j in vector_jobs('proofs',1)
                        if sizes[j[1]]==1024 and j[5]=='short' and j[0].endswith('.0')]
        assert len(first_proofs)==24
        expected.extend(first_proofs)
        assert len(expected) == len({job[0] for job in expected})
        expected.sort(key=lambda j:(j[3]!='composite',j[3]=='prime' and j[4]=='miller',-sizes[j[1]], j[0]))
        queues={n:deque(job for job in expected if job[0] not in done and width(job)==n) for n in (1,2,3)}
        session=dict(start=now(), load_before=os.getloadavg(), allocations=[], completed_cells=0,
                     command=['python3','-B',os.path.relpath(__file__),*sys.argv[1:]])
        data['sessions'].append(session)
        running={}
        status='failed'
        last=None
        def save(state):
            data['status']=state
            tmp=MANIFEST.with_suffix('.tmp')
            tmp.write_text(json.dumps(data,indent=2)+'\n')
            tmp.replace(MANIFEST)
        try:
            while any(queues.values()) or running:
                allocation=json.loads(CAP.read_text())
                budget=allocation['lanes']
                assert isinstance(budget,int) and 0<=budget<=4 and isinstance(allocation['other_project_jobs'],list)
                if allocation != last:
                    session['allocations'].append(dict(utc=now(),**allocation))
                    save('running')
                    last=allocation
                free=budget-sum(n for _,_,n in running.values())
                for n in (3,2,1):
                    while free>=n and queues[n]:
                        job=queues[n].popleft()
                        child=subprocess.Popen([BINARY],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
                        running[child.stdout]=(child,job,n)
                        child.stdin.write('\t'.join(map(str,job))+'\n')
                        child.stdin.close()
                        free-=n
                if not running:
                    status='waiting_for_lanes' if budget else 'paused'
                    break
                ready,_,_=select.select(list(running),[],[],2)
                for pipe in ready:
                    child,job,_=running.pop(pipe)
                    raw=pipe.read()
                    if child.wait():
                        raise RuntimeError(f'decision child failed for {job[0]}')
                    bad=verify_row(job,raw)
                    assert job[0] not in done
                    stream.write(raw)
                    done.add(job[0])
                    session['completed_cells']+=1
                    if bad:
                        data['disagreements'].append(dict(key=job[0],count=bad))
                        save('running')
                        if job[3]=='prime':
                            raise ValueError('rejected certified prime '+job[0])
            else:
                status='complete'
        finally:
            for child,_,_ in running.values():
                child.terminate()
                child.wait()
            session.update(end=now(),load_after=os.getloadavg())
            save(status)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prebuilt-sha', required=True)
    args=p.parse_args()
    run(args.prebuilt_sha)
