"""Independently qualify, verify and draw the fixed comparison; no new solves."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

REPO=Path(__file__).resolve().parents[3]
ARCHIVE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/communication-identity-v1')
ENV=dict(os.environ,PYTHONPATH=str(REPO),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
         MKL_NUM_THREADS='1',MPLCONFIGDIR='/tmp/communication-identity-mpl')


def step(name,args):
    result=subprocess.run([sys.executable,*args],cwd=REPO,env=ENV,text=True,capture_output=True)
    (ARCHIVE/(name+'.log')).write_text(result.stdout+result.stderr)
    if result.returncode:raise RuntimeError(name+' failed; see '+str(ARCHIVE/(name+'.log')))


def main():
    step('audit',['-m','benchmarks.stage_response.communication_identity_audit',str(ROOT)])
    shutil.copyfile(ROOT/'independent_audit.json',ARCHIVE/'independent_audit.json')
    result=json.loads((ROOT/'result.json').read_text());audit=json.loads((ROOT/'independent_audit.json').read_text())
    if not (result['complete'] and result['numerical_pass'] and audit['qualified']):
        raise ValueError('Both stages must qualify before combined outcome interpretation')
    (ROOT/'progress.json').write_text(json.dumps(dict(phase='qualified_complete',complete=True,
        independently_qualified=True,elapsed_seconds=result['elapsed_seconds']),indent=2)+'\n')
    step('verification',[str(ARCHIVE/'verify.py')])
    step('plot',['-m','benchmarks.stage_response.communication_identity_plot',str(ROOT)])
    for name in ['communication-identity-formation','communication-identity-causal','communication-identity-ligand-transients']:
        for ext in ['png','svg']:
            shutil.copyfile(ROOT/(name+'.'+ext),REPO/'docs/images'/(name+'.'+ext))
    print(json.dumps(dict(complete=True,independently_qualified=True,verification_pass=True,
                         figures=3,new_chemical_preparations=0,new_developmental_histories=0)))


if __name__=='__main__':main()
