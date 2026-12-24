"""Record representative full coupled finite-difference endpoint Jacobians.

Run from repository root. Writes NPZ matrices and JSON metadata only inside
this audit folder; it reads but never alters original study trajectories.
"""
import hashlib
import json
from pathlib import Path

import numpy as np

from embryo import identity_mode_ramp as M

ROOT=Path.cwd()
REVIEW=ROOT/'archive/study-reviews/2026-11-20-identity-window-hold'
DATA=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-withdrawal-v1')


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    registration=json.loads((DATA/'registration.json').read_text())
    for p,h in registration['sha256'].items():
        if digest(Path(p)) != h:
            raise ValueError('Run pin changed: '+p)
    records={tuple(x['task']):x for x in json.loads((DATA/'cases.json').read_text())}
    cfg=json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())
    model,_=M.make_model(cfg,'shared',16)
    arms=[('alternating_plus','abrupt','sham','Radau'),
          ('long_plus','abrupt','sham','Radau'),
          ('alternating_plus','hold','sham','Radau')]
    matrices={}; reports=[]
    for i,key in enumerate(arms):
        path=DATA/'cases'/('-'.join(key)+'.npz')
        sha=digest(path)
        if sha != records[key]['saved_array_sha256']:
            raise ValueError('Case hash mismatch '+str(key))
        with np.load(path,allow_pickle=False) as z:
            if z['times'][-1] != 1200.: raise ValueError('incomplete endpoint')
            y=z['state'][-1,:65].copy()
        source=.00516 if key[1]=='hold' else 0.
        def rhs(x):
            v=model.rhs(0.,x);v[64]+=source
            return v
        h=1e-6; eye=np.eye(len(y))
        fd=np.column_stack([(rhs(y+h*eye[j])-rhs(y-h*eye[j]))/(2*h) for j in range(len(y))])
        analytic=model.jacobian(0.,y); eigenvalues=np.linalg.eigvals(fd)
        matrices.update({f'state_{i}':y, f'fd_jacobian_{i}':fd,
                         f'analytic_jacobian_{i}':analytic, f'eigenvalues_{i}':eigenvalues})
        reports.append({'array_index':i,'task':list(key),'input_path':str(path),'input_sha256':sha,
                        'source':source,'time':1200.,'max_rhs_abs':float(np.max(abs(rhs(y)))),
                        'finite_difference_step':h,
                        'max_fd_analytic_difference':float(np.max(abs(fd-analytic))),
                        'max_real_eigenvalue':float(np.max(eigenvalues.real))})
    matrix_path=REVIEW/'withdrawal_endpoint_matrices.npz'
    np.savez_compressed(matrix_path,**matrices)
    result={'method':'full 65-variable coupled RHS, centered per-component finite differences',
            'pins':registration['sha256'],'selected_cases':reports,
            'matrices_path':str(matrix_path),'matrices_sha256':digest(matrix_path),
            'caveats':['local linear stability at sampled endpoints only',
                       'current code matches recorded follow-up pins but original parent omitted circuit/runtime pins',
                       'source removal retains endogenous secretion, degradation and shared ligand coupling']}
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
