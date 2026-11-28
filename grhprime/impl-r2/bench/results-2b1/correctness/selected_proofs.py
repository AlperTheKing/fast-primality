"""Check the regression input with the reference proof and one 2048-bit input with both kernels."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import tomllib
from campaign import HEADER, OUT, VECTORS, digest, now, records, vector_jobs
from vector_pool import BINARY, verify_row
from vectors import load_done


def run(binary_sha):
    assert digest(BINARY)==binary_sha
    rows=OUT/'vectors-selected-proofs.tsv'
    manifest=OUT/'vectors-selected-proofs-manifest.json'
    inputs=records()
    regression=next(r[0] for r in inputs if r[-1])
    control=next(r[0] for r in inputs if r[2]=='prime' and r[3]==2048)
    choices=[(regression,'ref'),(control,'neon'),(control,'ref')]
    keys={f'{record}.miller.short.{kernel}.3.gated.0' for record,kernel in choices}
    jobs={j[0]:j for j in vector_jobs('proofs',3) if j[0] in keys}
    assert keys==jobs.keys()
    paths=[BINARY,Path('Cargo.toml'),Path('Cargo.lock'),Path('examples/decision_campaign.rs'),
           *[OUT/f for f in ['campaign.py','vectors.py','vector_pool.py','selected_proofs.py']],VECTORS/'primes.jsonl']
    identity={os.path.relpath(p):digest(p) for p in paths}
    profile=tomllib.loads(Path('Cargo.toml').read_text())['profile']['release']
    assert profile=={'lto':'thin','opt-level':3,'codegen-units':1}
    data=json.loads(manifest.read_text()) if manifest.is_file() else dict(release_profile=profile,sha256=identity,
        reproduction_build_command=['cargo','build','--release','--offline','--locked','--example','decision_campaign'],
        sessions=[],keys=sorted(keys))
    assert data['sha256']==identity
    with rows.open('a',buffering=1) as out:
        fcntl.flock(out,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if out.tell()==0:
            out.write('\t'.join(HEADER)+'\n')
        done=load_done()
        session=dict(start=now(),load_before=os.getloadavg(),other_project_jobs=json.loads(os.environ['GRH_CONCURRENT_JOBS']),
                     command=['python3','-B',os.path.relpath(__file__),*sys.argv[1:]],completed=[])
        data['sessions'].append(session)
        def save(status):
            data['status']=status
            temp=manifest.with_suffix('.tmp');temp.write_text(json.dumps(data,indent=2)+'\n');temp.replace(manifest)
        save('running')
        try:
            for record,kernel in choices:
                key=f'{record}.miller.short.{kernel}.3.gated.0'
                if key in done:
                    continue
                job=jobs[key]
                result=subprocess.run([BINARY],input='\t'.join(map(str,job))+'\n',stdout=subprocess.PIPE,text=True,check=True)
                errors=verify_row(job,result.stdout)
                out.write(result.stdout)
                session['completed'].append(key)
                save('running')
                if errors:
                    raise ValueError('rejected certified prime '+key)
        except BaseException:
            save('interrupted')
            raise
        session.update(end=now(),load_after=os.getloadavg())
        save('complete')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prebuilt-sha',required=True)
    run(p.parse_args().prebuilt_sha)
