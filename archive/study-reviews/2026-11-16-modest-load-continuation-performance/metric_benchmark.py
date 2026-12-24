"""Independent matrix-free versus archived assembled metric benchmark.

Uses matched, uniformly spread saved midpoint samples. Not a replacement audit.
"""
from collections import Counter
from pathlib import Path
import importlib.util
import json
import time
import numpy as np

HERE=Path(__file__).resolve().parent
old=HERE.parent/'2026-11-16-deformable-shared-gap'/'static_audit.py'
spec=importlib.util.spec_from_file_location('orig_metric',old)
module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
source=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/modest-load-relaxation-continuation-v1/load0_dt8192.npz')
with np.load(source) as z:
    x=z['mid_x'];v=z['mid_velocity'];cells=[z['cell_faces_0'],z['cell_faces_1']];patch=z['interface_faces']
    count=min(48,len(x));inds=np.linspace(0,len(x)-1,count,dtype=int)
    x=x[inds];v=v[inds]
counts=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in patch for k in range(3))
edges=np.array([e for e,c in counts.items() if c==1],int)

def fast_mv(x,v):
    n=len(x);ret=np.zeros((n,3));gap=0.;xyz=v[:-1].reshape(n,3)
    lens=np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1)
    for k,faces in enumerate(cells):
        u=xyz.copy();sgn=.5 if k==0 else -.5;u[:,2]+=sgn*v[-1]
        shell=np.zeros_like(ret)
        for conn,weights,den in ((faces,module.areas(x,faces),12),(edges,.2*lens,6)):
            local=u[conn]; contributions=(local+local.sum(axis=1)[:,None,:])*(weights/den)[:,None,None]
            np.add.at(shell,conn.ravel(),contributions.reshape(-1,3))
        ret+=shell;gap+=sgn*shell[:,2].sum()
    return np.r_[ret.ravel(),gap]

start=time.perf_counter();ref=[module.shell_metric(xx,cells,patch)@vv for xx,vv in zip(x,v)];tref=time.perf_counter()-start
start=time.perf_counter();fast=[fast_mv(xx,vv) for xx,vv in zip(x,v)];tfast=time.perf_counter()-start
md=max(float(np.max(np.abs(a-b))) for a,b in zip(ref,fast))
qd=max(float(abs(vi@a-vi@b)) for vi,a,b in zip(v,ref,fast))
report={'samples':count,'reference_seconds':tref,'matrix_free_seconds':tfast,'speedup':tref/tfast,
'max_action_difference':md,'max_quadratic_difference':qd,
'scope':'Evenly spaced saved midpoint sample only. Does not verify all frames, time integration, event checks, geometry, energy or complete-audit equivalence.'}
print(json.dumps(report,indent=2))
(HERE/'metric-benchmark.json').write_text(json.dumps(report,indent=2)+'\n')
