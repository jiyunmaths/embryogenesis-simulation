"""Post-hoc saved-field diagnostics, not replacement acceptance gates."""
import importlib.util
import json
from pathlib import Path
import sys
import numpy as np
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo import moving_ternary_stable as model
from embryo import junction_ternary as correction
ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-ternary-stable-20261108')
p = json.loads((ROOT/'protocol.json').read_text()); c = p['config']; records = []
for job in p['jobs']:
    if job['seed'] != 0: continue
    folder = ROOT/'cases'/job['key']; h = json.loads((folder/'history.json').read_text())
    x,y = model.coordinates(job['dx']); fixed = x*x+y*y >= c['radius']**2
    with np.load(folder/'fields.npz', allow_pickle=False) as fields:
        for k in range(20,25):
            u = fields[f'p{k:04d}']; obs=h[k]; local=obs['local']; idx=tuple(local['worst_index'])
            _, f = model.energy_force(u,model.tensions(),job['dx'],c['delta'])
            _, added = correction.correction(u,model.tensions(),job['dx'],c['delta'],1.)
            def slope(force): return float(force[(3,)+idx]-np.dot(u[(slice(0,3),)+idx],force[(slice(0,3),)+idx]))
            v=model.velocity(u,f,fixed); rate_idx=np.unravel_index(np.argmax(abs(v)),v.shape)
            records.append(dict(key=job['key'],time=obs['time'],local=local,
                local_position=[float(x[idx]),float(y[idx])],
                baseline_slope_density=slope(f-added),correction_slope_density=slope(added),
                total_slope_density=slope(f),
                peak_rate=float(abs(v[rate_idx])),peak_rate_index=list(map(int,rate_idx)),
                peak_rate_position=[float(x[rate_idx[1:]]),float(y[rate_idx[1:]])],
                peak_rate_fractions=u[:,rate_idx[1],rate_idx[2]].tolist(),
                simplex_error_at_slope=float(abs(u[:,idx[0],idx[1]].sum()-1))))
report=dict(post_hoc=True,acceptance_gates_changed=False,records=records)
Path(__file__).with_name('diagnostics.json').write_text(json.dumps(report,indent=2)+'\n')
for spacing in c['spacings']:
    rows=[r for r in records if f'dx{spacing:g}_' in r['key']]
    print('dx',spacing,'minS',min(r['total_slope_density'] for r in rows),'maxS',max(r['total_slope_density'] for r in rows),
          'maxL',max(r['local']['maximum_growth_coefficient'] for r in rows))
    print('last',json.dumps(rows[-1],indent=2))
