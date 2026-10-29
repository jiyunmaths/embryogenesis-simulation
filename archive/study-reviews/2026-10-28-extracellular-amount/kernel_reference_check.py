"""Close a coverage gap: execute the kernel against the registered exact references.

The original driver produced analytical solver references using the matrix
operator directly. This supplement keeps those conditions/gates and calls the
new amount kernel. No original output or registered tolerance is modified.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import json,time,shutil
from datetime import datetime,timezone
import numpy as np
from scipy.integrate import solve_ivp
from embryo.extracellular_amount import AmountRegulatoryNetwork
from embryo.frozen_assays import digest,write

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-amount-qualification')
folder=root/'kernel_reference_check'
if folder.exists():raise FileExistsError(folder)
p=json.loads((root/'protocol.json').read_text());s=json.loads((root/'summary.json').read_text());c=p['config']
for group in ['source_sha256','input_sha256']:
    for f,h in p[group].items():assert digest(f)==h
files=[Path(__file__),Path('embryo/extracellular_amount.py'),Path('embryo/extracellular.py'),Path('embryo/regulation.py')]
inputs=[root/'protocol.json',root/'summary.json']+[Path(r['path']) for r in s['exact']]
folder.mkdir()
for f in files:
    dest=folder/'source_snapshot'/f.resolve().relative_to(Path.cwd());dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,dest)
write(folder/'protocol.json',dict(created_utc=datetime.now(timezone.utc).isoformat(),
    reason='Original analytical trajectories used a direct matrix RHS. Execute the amount kernel under the identical registered problems before accepting analytical coverage.',
    conditions='Unchanged four exact-reference cases, solver tolerances and analytical/amount gates from the parent protocol.',
    source_sha256={str(f.resolve()):digest(f) for f in files},input_sha256={str(f.resolve()):digest(f) for f in inputs}))
start=time.monotonic();rows=[]
for rec in s['exact']:
    z=dict(np.load(rec['path']));E0=np.array([.2,.35,.25]);Q0=z['Q0'];times=z['times']
    base=AmountRegulatoryNetwork([1,1.4],E0,z['g'],np.array([0,2]),[0,0],[0,0],0.,.2,tau_g=.3,tau_f=.4)
    paths={}
    for method in ['Radau','BDF']:
        chunks=[];state=Q0
        intervals=[(0.,2.,z['g']),(2.,4.,z['g_after'])] if rec['name']=='switch' else [(0.,4.,z['g'])]
        for lo,hi,g in intervals:
            def snapshot(t):
                if rec['name']=='switch':return base.with_geometry(conductance=g)
                return base.with_geometry(capacities=E0*np.exp(float(z['r'])*t),conductance=g*np.exp(.1*t))
            def rhs(t,Q):
                terms=snapshot(t).signal_terms(np.zeros(2),Q)
                return terms['secretion']-terms['bulk_loss']-terms['uptake_loss']+terms['exchange']
            def jac(t,Q):
                model=snapshot(t)
                return model.jacobian(np.r_[np.ones(4),Q])[4:,4:]
            ts=times[(times>=lo)&(times<=hi)]
            fit=solve_ivp(rhs,(lo,hi),state,method=method,jac=jac,t_eval=ts,rtol=c['rtol'],atol=c['atol'])
            assert fit.success and np.all(fit.y>0);state=fit.y[:,-1];chunks.append(fit.y.T if not chunks else fit.y.T[1:])
        paths[method]=np.vstack(chunks)
    error=max(float(np.max(abs(q-z['exact']))/np.max(abs(z['exact']))) for q in paths.values())
    drift=max(float(np.max(abs(q.sum(1)-Q0.sum()))/Q0.sum()) for q in paths.values())
    out=folder/(rec['name']+'.npz');np.savez_compressed(out,**paths,times=times)
    rows.append(dict(name=rec['name'],path=str(out),sha256=digest(out),reference_path=rec['path'],relative_error=error,amount_drift=drift,
        passed=bool(error<c['limits']['analytic_relative'] and drift<c['limits']['amount_relative'])))
write(folder/'summary.json',dict(protocol_sha256=digest(folder/'protocol.json'),results=rows,passed=all(r['passed'] for r in rows),seconds=time.monotonic()-start))
print(json.dumps(dict(passed=all(r['passed'] for r in rows),seconds=time.monotonic()-start,max_relative=max(r['relative_error'] for r in rows),max_drift=max(r['amount_drift'] for r in rows)),indent=2))
