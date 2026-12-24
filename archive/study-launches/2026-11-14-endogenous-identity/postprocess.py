"""Qualify and describe the completed fixed battery without new trajectories."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path(__file__).resolve().parent
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/endogenous-identity-v1')
ENV = dict(os.environ, PYTHONPATH=str(REPO), OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
           MKL_NUM_THREADS='1', MPLCONFIGDIR='/tmp/endogenous-identity-mpl')


def step(name, args):
    result = subprocess.run([sys.executable, *args], cwd=REPO, env=ENV, capture_output=True, text=True)
    (ARCHIVE/(name+'.log')).write_text(result.stdout+result.stderr)
    if result.returncode: raise RuntimeError(name+' failed; see '+str(ARCHIVE/(name+'.log')))


def main():
    result = json.loads((ROOT/'result.json').read_text())
    if not result['complete']: raise ValueError('Incomplete scientific batch')
    step('audit', ['-m', 'benchmarks.stage_response.endogenous_identity_audit', str(ROOT)])
    shutil.copyfile(ROOT/'independent_audit.json', ARCHIVE/'independent_audit.json')
    audit = json.loads((ROOT/'independent_audit.json').read_text())
    if not (result['numerical_pass'] and audit['qualified']):
        raise ValueError('Scientific results do not pass independent numerical qualification')
    progress = dict(phase='qualified_complete', complete=True, independently_qualified=True,
        trajectory_count=result['trajectory_count'], segments=result['segments'],
        producer_elapsed_seconds=result['elapsed_seconds'], independent_audit_seconds=audit['elapsed_seconds'])
    tmp = ROOT/'progress.json.tmp'
    tmp.write_text(json.dumps(progress, indent=2)+'\n'); tmp.replace(ROOT/'progress.json')
    step('verification', [str(ARCHIVE/'verify.py'), str(ROOT)])
    step('description', [str(ARCHIVE/'describe.py')])
    step('plot', ['-m', 'benchmarks.stage_response.endogenous_identity_plot', str(ROOT)])
    for name in ['endogenous-identity-cohort', 'endogenous-identity-profiles', 'endogenous-identity-rewiring']:
        for ext in ['png', 'svg']:
            shutil.copyfile(ROOT/(name+'.'+ext), REPO/'docs/images'/(name+'.'+ext))
    print(json.dumps(dict(complete=True, independently_qualified=True, verification_pass=True,
                         figures=3, new_chemical_preparations=0, new_developmental_histories=0)))


if __name__ == '__main__': main()
