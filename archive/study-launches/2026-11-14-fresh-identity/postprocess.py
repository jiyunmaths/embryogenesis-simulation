"""Independently qualify saved fresh-identity outputs without new solves."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

REPO=Path(__file__).resolve().parents[3]
ARCHIVE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fresh-identity-v1')
ENV=dict(os.environ,PYTHONPATH=str(REPO),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',MPLCONFIGDIR='/tmp/fresh-identity-mpl')


def step(name,args):
    outcome=subprocess.run([sys.executable,*args],cwd=REPO,env=ENV,capture_output=True,text=True)
    (ARCHIVE/(name+'.log')).write_text(outcome.stdout+outcome.stderr)
    if outcome.returncode:raise RuntimeError(name+' failed; see '+str(ARCHIVE/(name+'.log')))


def main():
    result=json.loads((ROOT/'result.json').read_text())
    if not result['complete']:raise RuntimeError('Incomplete production; preserve the registered failure before interpreting or extending it')
    step('audit',['-m','benchmarks.stage_response.fresh_identity_audit',str(ROOT)])
    shutil.copyfile(ROOT/'independent_audit.json',ARCHIVE/'independent_audit.json')
    audit=json.loads((ROOT/'independent_audit.json').read_text())
    if not(result['numerical_pass'] and audit['qualified']):raise RuntimeError('Unqualified numerical evidence')
    # Science is complete and qualified before the read-only integrity freeze.
    # Documentation and figure packaging continue in this helper afterward.
    temporary=ROOT/'progress.json.tmp'
    temporary.write_text(json.dumps(dict(phase='qualified_complete',complete=True,
        trajectory_count=result['trajectory_count'],segments=result['segments'],
        numerical_pass=True,independently_qualified=True,
        producer_elapsed_seconds=result['elapsed_seconds'],
        independent_audit_seconds=audit['elapsed_seconds']),indent=2)+'\n')
    temporary.replace(ROOT/'progress.json')
    step('verification',[str(ARCHIVE/'verify.py'),str(ROOT)])
    step('description',[str(ARCHIVE/'describe.py')])
    step('plot',['-m','benchmarks.stage_response.fresh_identity_plot',str(ROOT)])
    (REPO/'docs/images').mkdir(exist_ok=True)
    figures=['fresh-identity-formation','fresh-identity-context','fresh-identity-inheritance']
    for name in figures:
        for suffix in ['png','svg']:
            shutil.copyfile(ROOT/(name+'.'+suffix),REPO/'docs/images'/(name+'.'+suffix))
    print(json.dumps(dict(complete=True,numerical_pass=True,independently_qualified=True,
        read_only_verification_pass=True,figure_count=3,new_chemical_preparations=24,new_developmental_histories=0)))


if __name__=='__main__':main()
