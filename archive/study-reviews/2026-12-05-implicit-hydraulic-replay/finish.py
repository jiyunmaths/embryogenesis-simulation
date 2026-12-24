"""Finish the registered experiment with audits and reporting, without altering runs."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import time

P=Path(__file__).resolve().parent
folders=[P/f'BDF-{h:g}-{f:g}-48' for h,f in ((.01,1),(.005,1),(.0025,1),(.005,.1))]
def write(name,value):
 tmp=P/(name+'.tmp');tmp.write_text(json.dumps(value,indent=2)+'\n');tmp.replace(P/name)
def main():
 start=time.monotonic()
 while not all((x/'summary.json').exists() for x in folders):
  log=(P/'run.log').read_text()
  rows=[dict(branch=x.name,intervals=len(list(x.glob('interval-*.npz'))),complete=(x/'summary.json').exists()) for x in folders]
  failure='Traceback (most recent call last)' in log
  write('pipeline-status.json',dict(state='failed' if failure else 'running',branches=rows))
  if failure: raise RuntimeError('Replay failed; see run.log. No completion claim.')
  if time.monotonic()-start>6*3600: raise TimeoutError('Registered replay remains incomplete after six hours')
  time.sleep(15)
 env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLCONFIGDIR='/tmp/mpl-implicit')
 for file in ('audit.py','radau_audit.py','figure.py'):
  with (P/(file+'.log')).open('w') as out:
   subprocess.run([sys.executable,str(P/file)],check=True,stdout=out,stderr=subprocess.STDOUT,env=env)
 a=json.loads((P/'audit.json').read_text());r=json.loads((P/'radau-audit.json').read_text())
 amounts=max(max(x['maximum_owned_difference']) for x in a['comparisons'])
 water=max(x['maximum_owned_difference'][0] for x in a['comparisons'])
 salt=max(x['maximum_owned_difference'][1] for x in a['comparisons'])
 films=max(max(x['maximum_film_difference']) for x in a['comparisons'])
 lifts=max(x['maximum_lift_difference'] for x in a['comparisons'])
 share=max(x['maximum_share_difference'] for x in a['comparisons'])
 budget=max(max(map(abs,x['budget_error'])) for x in a['branches'])
 bank=max(abs(x['film_error']) for x in a['branches'])
 passed=a['full_state_converged'] and a['maintenance'] and r['passed']
 text=f'''# Final assessment: implicit 1314 hydraulic replay

Numerical qualification of the **corrected native-force wetness law**: **{'PASS' if passed else 'FAIL'}**. The original exact-dry native-force system is not qualified by this result. All four corrected-law replays completed through t=48.

## Registered comparisons

Across maximum steps 0.01, 0.005 and 0.0025, plus tenfold tighter tolerances at 0.005, the largest common-time differences were:

| State/readout | Maximum difference | Gate |
|---|---:|---:|
| Owned water | {water:.9g} | 1e-6 model units |
| Owned salt | {salt:.9g} | 1e-6 model units |
| Film amounts | {films:.9g} | 1e-6 model units |
| Native lifts | {lifts:.9g} | 1e-6 native units |
| Cavity share | {100*share:.9g} percentage points | 0.01 percentage points |

Minimum dominant shares: {', '.join(f"{100*x['minimum_share']:.6f}%" for x in a['branches'])}. Final shares: {', '.join(f"{100*x['final_share']:.6f}%" for x in a['branches'])}.

Maximum water/salt budget residual: {budget:.9g}; maximum film charge/release residual: {bank:.9g}. Full audit comparisons and native-storage checks are in `audit.json`; the frozen final-interval Radau comparison {'passed' if r['passed'] else 'failed'} (`radau-audit.json`). Accepted states, fixed observations and geometry boundaries were checked; this is not interval certification of every dense-output point.

## What changed, and what did not

The implicit amount/source solve uses BDF with event-aligned stress activation and conservative film-emptying events. Its driven native lifts use a separate error-controlled integrator because accepted native slit liquid storage remains zero. The nonlinear solve and accepted-state reconstruction are distinct. Rejected evaluations do not add sources or change native blocking state.

The original native-force law turned any positive water into full eligibility. The diagnostic in `lift-dry-sensitivity.json` found a 0.03835 target-lift jump at unresolved water near 1e-25. Original attempts and logs are preserved. The corrected branch uses the two pre-existing continuous wetness factors for native-force activation. This is an explicit constitutive correction; success cannot be attributed to the implicit solver alone. Pressure, water/salt transport, pumping, donor supply and cavity criterion are unchanged. Local amount/film rate consistency, corrected native-lift consistency, Jacobian and dense-output fixtures passed.

## Scientific limit

This is maintenance of an inherited cavity on a prescribed 1314 geometry replay, not spontaneous coalescence from a zygote. Its independent cavity retains an inherited wall/pumping-area proxy; no explicit lumen wall or excluded cell volume is added. Unlimited donor supply remains imposed. These numerical results cannot establish a physical blastocoel or explain embryo shape symmetry breaking. Source hashes and detailed pilot amendments are retained in `registration.sha256` and `protocol.md`.

![Refinement](implicit-refinement.png)
'''
 (P/'assessment.md').write_text(text)
 write('pipeline-status.json',dict(state='complete',qualified=passed,full_state_converged=a['full_state_converged'],maintenance=a['maintenance'],radau_passed=r['passed']))
 notebook=P.parents[2]/'docs/lab_notebook.md'
 heading='### 2026-12-05 — Completed error-controlled 1314 hydraulic replay'
 if heading not in notebook.read_text():
  with notebook.open('a') as out:
   out.write(f"\n\n{heading}\n\nCorrected native-force wetness branch {'passed' if passed else 'failed'} the registered full-state/cavity gates. Four BDF clock/tolerance runs reached t=48; maximum owned water/salt differences {water:.6g}/{salt:.6g}, minimum cavity share {100*min(x['minimum_share'] for x in a['branches']):.5f}%. Frozen final-interval Radau audit {'passed' if r['passed'] else 'failed'}. Original exact-dry native-force attempts remain unqualified. This is inherited-cavity maintenance with prescribed geometry and unlimited donors, not new cavity formation. See [assessment](../archive/study-reviews/{P.name}/assessment.md).\n")
 # Preserve a local archive. External copying is a separate authorized operation.
 target=P.parent/(P.name+'.tar.gz')
 with tarfile.open(target,'w:gz') as tar:
  tar.add(P,arcname=P.name,filter=lambda info: None if '__pycache__' in info.name else info)
 digest=hashlib.file_digest(target.open('rb'),'sha256').hexdigest()
 target.with_suffix(target.suffix+'.sha256').write_text(digest+'  '+target.name+'\n')
 print('finished',passed,digest,flush=True)

if __name__=='__main__':main()
