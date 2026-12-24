"""Launch exactly the frozen growing-population local challenge, at bounded memory/threads."""
import json
import os
from pathlib import Path
import resource
import subprocess
import sys

REPO=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(REPO))
from benchmarks.stage_response.growing_identity_challenge import sha

ARCHIVE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/growing-identity-challenge-v1')


def main():
    preflight=json.loads((ARCHIVE/'preflight.json').read_text())
    if not preflight['passed']:raise ValueError('Passing official preflight required')
    for name,pin in preflight['sources'].items():
        if sha(REPO/name)!=pin:raise ValueError('Scientific source changed after preflight: '+name)
    if ROOT.exists():raise FileExistsError(ROOT)
    env=dict(os.environ,PYTHONPATH=str(REPO),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    resource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))
    with (ARCHIVE/'run.log').open('x') as log:
        result=subprocess.run([sys.executable,'-m','benchmarks.stage_response.growing_identity_challenge',
            '--protocol',str(REPO/'docs/growing_identity_challenge_protocol.json'),'--output',str(ROOT)],
            cwd=REPO,env=env,stdout=log,stderr=subprocess.STDOUT)
    print(json.dumps(dict(returncode=result.returncode,output=str(ROOT))))
    if result.returncode:raise SystemExit(result.returncode)


if __name__=='__main__':main()
