"""Independently reconstruct two Newton updates for each saved trial.

This audits a saved-trial replay, not a fresh trajectory or event.
"""
import hashlib
import importlib.util
import json
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from benchmarks.rim_graded_subdivision import quality

HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-retraction-replay-v1')
OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
STATIC=HERE.parent/'2026-11-16-deformable-shared-gap/static_audit.py'
spec=importlib.util.spec_from_file_location('independent_static',STATIC)
s=importlib.util.module_from_spec(spec);spec.loader.exec_module(s)
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def reconstruct(x,cells,patch,target):
    x=x.copy(); free=s.topology(cells,patch); faces=np.concatenate((free[0],free[1],patch))
    cnt=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in patch for k in range(3))
    edges=np.asarray([edge for edge,c in cnt.items() if c==1],int)
    for _ in range(2):
        volumes=np.array([s.volume(x,c) for c in cells]); grad=np.stack([s.vgrad(x,c) for c in cells])
        rows=[];cols=[];vals=[]
        for conn,measure,den in ((faces,s.areas(x,faces),12),(edges,.2*np.linalg.norm(x[edges[:,1]]-x[edges[:,0]],axis=1),6)):
            for i in range(conn.shape[1]):
                for j in range(conn.shape[1]):
                    rows.extend(conn[:,i]);cols.extend(conn[:,j]);vals.extend(measure*(1+(i==j))/den)
        M=coo_matrix((vals,(rows,cols)),shape=(len(x),len(x))).tocsc(); lu=splu(M)
        inv=np.stack([lu.solve(g) for g in grad]); gram=np.einsum('kij,lij->kl',grad,inv)
        x+=-np.einsum('k,kij->ij',np.linalg.solve(gram,volumes-target),inv)
    return x

def main():
    result=json.loads((ROOT/'result.json').read_text()); orig=json.loads((OLD/'result.json').read_text())
    errors=[]; rows={}; total=0
    if not result['passed'] or len(result['cases'])!=12: errors.append('producer result incomplete or failed')
    if result['pins_before']!=result['pins_after'] or any(sha(p)!=h for p,h in result['pins_before'].items()): errors.append('input or source pins changed')
    for name,row in sorted(result['cases'].items()):
        try:
            pf=ROOT/(name+'.npz'); old=OLD/(name+'.npz')
            if sha(pf)!=row['sha256'] or sha(old)!=orig['cases'][name]['sha256']:raise ValueError('hash mismatch')
            with np.load(old,allow_pickle=False) as a,np.load(pf,allow_pickle=False) as b:
                cells=[a['cell_faces_0'],a['cell_faces_1']];patch=a['interface_faces']; target=a['target_volumes']
                n=len(a['time'])-1; total+=2*n
                trial0=a['x'][:-1]+.5*np.diff(a['time'])[:,None,None]*a['velocity'][:-1,:-1].reshape(a['x'][:-1].shape)
                trial1=a['x'][:-1]+np.diff(a['time'])[:,None,None]*a['mid_velocity'][:,:-1].reshape(a['x'][:-1].shape)
                expected_trial=np.stack([trial0,trial1],axis=1).reshape((-1,)+trial0.shape[1:])
                expected_ref=np.stack([a['mid_x'],a['x'][1:]],axis=1).reshape((-1,)+trial0.shape[1:])
                if not (len(b['positions'])==2*n and np.array_equal(b['trials'],expected_trial) and np.array_equal(b['old_positions'],expected_ref)):raise ValueError('trial lineage')
                diff=[]; residual=[]; meshq=[]; patchq=[]
                for trial,producer in zip(expected_trial,b['positions']):
                    got=reconstruct(trial,cells,patch,target)
                    diff.append(float(np.max(abs(got-producer))))
                    residual.append(float(np.max(abs(np.array([s.volume(got,c) for c in cells])-target)/target)))
                    meshq.append(float(np.min(quality(got,np.concatenate(cells)))))
                    patchq.append(float(np.min(quality(got,patch))))
                old_diff=float(np.max(abs(b['positions']-expected_ref)))
                details={'passed':max(diff)<=1e-11 and max(residual)<=2e-13 and min(meshq)>=.15 and min(patchq)>=.5 and old_diff<=1e-11,
                         'trials':2*n,'reconstruction_difference':max(diff),'independent_volume_error':max(residual),
                         'minimum_mesh_quality':min(meshq),'minimum_patch_quality':min(patchq),'old_position_difference':old_diff,
                         'source_sha256':sha(old),'replay_sha256':sha(pf)}
                if not details['passed']:errors.append(name+' gate')
                rows[name]=details
                print(name,json.dumps(details),flush=True)
        except Exception as ex:errors.append(name+' '+repr(ex))
        (HERE/'independent-audit-progress.json').write_text(json.dumps({'cases':rows,'errors':errors},indent=2)+'\n')
    if total!=3584:errors.append('trial count')
    out={'passed':not errors,'errors':errors,'cases':rows,'trials':total,'source_result_sha256':sha(OLD/'result.json'),
         'replay_result_sha256':sha(ROOT/'result.json'),'auditor_sha256':sha(__file__),'independent_geometry_sha256':sha(STATIC),
         'scope':'saved trials only, not independent moving trajectories or contact event'}
    (HERE/'independent-audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print('final',json.dumps({'passed':out['passed'],'errors':errors,'trials':total}),flush=True)
    if errors: raise SystemExit(1)
if __name__=='__main__':main()
