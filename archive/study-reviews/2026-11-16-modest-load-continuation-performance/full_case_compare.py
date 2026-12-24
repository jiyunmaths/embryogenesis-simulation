"""Isolated full-case comparison, not a substitute for the independent audit.

Runs archived audit_case unchanged in this process with equivalent matrix-free
metric and cached topology in its local imported dependency; leaves original
script/process/files untouched. Compares all decision fields and maxima to the
completed independent audit. Values and hashes saved separately.
"""
from collections import Counter
from pathlib import Path
import hashlib
import importlib.util
import json
import os
import resource
import sys
import time
import numpy as np

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'2026-11-16-modest-load-continuation'
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/modest-load-relaxation-continuation-v1')
label='load0_dt8192'
files=[Path(__file__).resolve(),OLD/'independent_audit.py',OLD/('case-'+label+'.json'),ROOT/(label+'.npz'),ROOT/(label+'.json'),HERE.parent/'2026-11-16-deformable-shared-gap'/'static_audit.py',HERE.parent/'2026-11-16-deformable-shared-gap'/'moving_audit.py',HERE.parent/'2026-11-16-fixed-iteration-retraction'/'independent_audit.py']
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
soft,_=resource.getrlimit(resource.RLIMIT_AS)
if soft==resource.RLIM_INFINITY or soft>6*1024**3 or os.getenv('FULL_CASE_TIMEOUT')!='240':raise RuntimeError('requires registered memory and external time caps')
before={str(p):sha(p) for p in files}
spec=importlib.util.spec_from_file_location('ref_auditor',OLD/'independent_audit.py');a=importlib.util.module_from_spec(spec);spec.loader.exec_module(a)
reference=json.loads((OLD/('case-'+label+'.json')).read_text());signature=reference.pop('signature')
if signature['array']!=before[str(ROOT/(label+'.npz'))] or signature['record']!=before[str(ROOT/(label+'.json'))] or signature['auditor']!=before[str(OLD/'independent_audit.py')]:raise ValueError('reference signature mismatch')
with np.load(ROOT/(label+'.npz')) as z:
    cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces']
free=a.s.topology(cells,patch)
counter=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in patch for k in range(3))
edges=np.array([e for e,c in counter.items() if c==1],int)

def energy(x,cells_in,patch_in,g):
    return sum(a.s.areas(x,f).sum() for f in free)+(1.2+.8*(1-np.exp(-g/.1)))*a.s.areas(x,patch_in).sum()

class Metric:
    def __init__(self,x): self.x=x
    def __matmul__(self,v):
        n=len(self.x);ret=np.zeros((n,3));gap=0.;xyz=v[:-1].reshape(n,3)
        lens=np.linalg.norm(self.x[edges[:,0]]-self.x[edges[:,1]],axis=1)
        for k,faces in enumerate(cells):
            u=xyz.copy();sgn=.5 if k==0 else -.5;u[:,2]+=sgn*v[-1];shell=np.zeros_like(ret)
            for conn,weights,den in ((faces,a.s.areas(self.x,faces),12),(edges,.2*lens,6)):
                local=u[conn]; contribution=(local+local.sum(axis=1)[:,None,:])*(weights/den)[:,None,None]
                np.add.at(shell,conn.ravel(),contribution.reshape(-1,3))
            ret+=shell;gap+=sgn*shell[:,2].sum()
        return np.r_[ret.ravel(),gap]

a.s.energy=energy
a.s.shell_metric=lambda x,cells_in,patch_in:Metric(x)
rec=json.loads((ROOT/(label+'.json')).read_text())
start=time.monotonic();got=a.audit_case(label,rec,ROOT);elapsed=time.monotonic()-start
got.pop('start');got.pop('end')
exact_fields=('checks','errors','frames','midpoints')
exact={k:got[k]==reference[k] for k in exact_fields}
fields=sorted(set(got)-set(exact_fields))
differences={k:abs(float(got[k])-float(reference[k])) for k in fields}
after={str(p):sha(p) for p in files}
report={'reference_seconds':169.55,'isolated_seconds':elapsed,'observed_speedup':169.55/elapsed,
    'exact_decisions_and_counts':exact,'numeric_differences':differences,
    'same_inputs_after':before==after,'input_hashes':before,'reference_summary':reference,'isolated_summary':got,
    'passed_comparison':all(exact.values()) and max(differences.values())<=1e-12 and before==after,
    'scope':'One completed full 1536-step case using all original audit checks. Different implementation, floating order and machine-load timing; not an independent replacement, no event certificate.'}
(HERE/'full-case-comparison.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
print(json.dumps({k:report[k] for k in ('reference_seconds','isolated_seconds','observed_speedup','exact_decisions_and_counts','numeric_differences','same_inputs_after','passed_comparison')},indent=2))
if not report['passed_comparison']:sys.exit(1)
