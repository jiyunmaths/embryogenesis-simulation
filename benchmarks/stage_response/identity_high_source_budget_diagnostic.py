"""Post-failure replay of one worst path, with a predeclared tighter comparison."""
import hashlib
import json
from pathlib import Path
import sys
import time
import os
import platform
import resource
import scipy
import numpy as np
from embryo.reporting import write_json
from benchmarks.stage_response import identity_high_source_ramp as H
from embryo import identity_mode_ramp as M

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(sys.argv[1])
OLD = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-high-source-ramp-v1')
soft, hard=resource.getrlimit(resource.RLIMIT_AS)
if soft == resource.RLIM_INFINITY or soft > 6*1024**3 or os.environ.get('IDENTITY_DIAGNOSTIC_TIMEOUT_SECONDS') != '120':
    raise RuntimeError('requires declared process and external wall limits')
H.install_high_source()
OUT.mkdir(exist_ok=False, parents=True)
source_files=[Path(__file__).resolve(), ROOT/'docs/identity_high_source_budget_diagnostic_protocol.json',
              OLD/'result.json', OLD/'cases/shared-ramp-uniform-BDF.npz', OLD/'cases/shared-ramp-uniform-BDF.json']
before=H.pins() | {str(p):H.sha(p) for p in source_files}
write_json(OUT/'manifest.json',{'source_hashes':before,'python':sys.version,'numpy':np.__version__,
    'scipy':scipy.__version__,'platform':platform.platform(),'rlimit_as_soft_bytes':soft,
    'rlimit_as_hard_bytes':hard,'external_wall_timeout_seconds':120,
    'thread_env':{k:os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS')}},sort_keys=True)
parent = json.loads(H.PARENT.read_text())
model, graph = M.make_model(parent, 'shared', H.N)
y0 = M.initial(parent, 'shared', 'uniform')
fun, jac = M.functions(model, graph, 'shared', True, H.N)
results = {}
for name,rtol,atol in [('replay',1e-10,1e-12),('fine',1e-11,1e-13)]:
    x = H.solve_segments(fun,jac,y0,'BDF',rtol=rtol,atol=atol)
    sig, prod, loss = H.max_budget(x['internal_state'],x['internal_times'],'shared',H.N*parent['common_signal'])
    external=H.N*np.array([M.source_integral(t,True) for t in x['internal_times']])
    residual = sig-H.N*parent['common_signal']-prod+loss-external
    scale=np.maximum.reduce([np.full_like(prod,H.N*parent['common_signal']),np.abs(prod),np.abs(loss),np.abs(external),np.full_like(prod,1e-12)])
    j=int(np.argmax(abs(residual)/scale))
    np.savez_compressed(OUT/f'{name}.npz',**x,residual=residual,residual_scale=scale)
    results[name]={'max_relative_budget':float(abs(residual[j])/scale[j]),'time_at_max':float(x['internal_times'][j]),'absolute_residual':float(abs(residual[j]))}
with np.load(OLD/'cases/shared-ramp-uniform-BDF.npz') as d:
    old=d['state']
with np.load(OUT/'replay.npz') as d:
    sampled=d['state']
scales=np.r_[np.tile(model.cell.upper_bounds,H.N),model.reference.signal_upper_bound+H.PEAK_SOURCE/parent['ligand_parameters']['kdf'],1.,1.]
results['max_replay_normalized_sample_difference']=float(np.max(abs(old-sampled)/scales))
old_report=json.loads((OLD/'cases/shared-ramp-uniform-BDF.json').read_text())
results['old_max_budget']=old_report['max_ligand_budget_relative']
results['replay_matches']=bool(results['max_replay_normalized_sample_difference']<=1e-10 and abs(results['replay']['max_relative_budget']-results['old_max_budget'])<=5e-13)
results['fine_residual_smaller']=bool(results['fine']['max_relative_budget'] < results['replay']['max_relative_budget'])
after=H.pins() | {str(p):H.sha(p) for p in source_files}
results['pins_unchanged']=before==after
results['scope']='One post-failure diagnostic; not full-panel acceptance.'
write_json(OUT/'result.json',results,sort_keys=True)
print(json.dumps(results,indent=2))
