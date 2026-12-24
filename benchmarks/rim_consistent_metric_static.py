"""Preregistered static gate for consistent P1 friction, no trajectories."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import eigsh
from benchmarks.rim_force_metric_diagnostic import prolongation, normerr
from benchmarks.rim_uniform_refinement import uniform_refine
from benchmarks.rim_line_friction_static import OLD, REVIEW
from benchmarks.rim_moving_balanced_cap import clean, sha
from embryo.rim_consistent_metric import ConsistentMetricDoublet

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / 'docs/rim_consistent_metric_protocol.md'

def get_start(shape,n):
    with np.load(OLD/f'{shape}_n{n}_dt1024.npz',allow_pickle=False) as z:
        return z['states'][0].copy(), [z['cell_faces_0'].copy(),z['cell_faces_1'].copy()], z['interface_faces'].copy(), z['target_volumes'].copy()

def make(x, cells, interface, targets):
    return ConsistentMetricDoublet(x, cells, interface, friction_length=.2, gamma_medium=1.,
        gamma_contact=1.2, mobility=.05, target_volumes=targets, minimum_triangle_quality=.15,
        minimum_area_scaled=1e-10, minimum_edge_scaled=1e-8)

def arrays(model, x):
    energy, gradient = model.energy_gradient(x)
    volumes, vg = model.volumes_and_gradients(x)
    velocity, info = model.velocity(x)
    area, line = model.metric_parts(x)
    m = area + .2 * line
    return dict(energy=energy, gradient=gradient, volumes=volumes, volume_gradients=vg,
        velocity=velocity, multipliers=info['multipliers'], dissipation=info['dissipation_rate'],
        area=area, line=line, metric=m, info=info)

def run(out):
    out = Path(out); out.mkdir(parents=True, exist_ok=False)
    sources = [Path(__file__).resolve(), PROTOCOL, ROOT/'embryo/rim_consistent_metric.py',
               ROOT/'embryo/rim_line_friction.py', ROOT/'embryo/vertex_doublet.py',
               ROOT/'embryo/vertex_mechanics_budgeted.py', ROOT/'embryo/vertex_mechanics_fast.py',
               ROOT/'benchmarks/rim_uniform_refinement.py', ROOT/'benchmarks/rim_force_metric_diagnostic.py',
               REVIEW, OLD/'result.json']
    sources += [OLD/f'{s}_n{n}_dt1024.npz' for n in (16,32,64) for s in ('control','shape')]
    prior=json.loads((OLD/'result.json').read_text()); audit=json.loads(REVIEW.read_text())
    if audit['producer_sha256']!=sha(OLD/'result.json') or not all(audit['checks'].values()):
        raise ValueError('source independent audit failed')
    for n in (16,32,64):
      for shape in ('control','shape'):
        key=f'{shape}_n{n}_dt1024'
        if prior['cases'][key]['states_sha']!=sha(OLD/(key+'.npz')) or not audit['cases'][key]['audit_passed']:
            raise ValueError('source array lacks independent audit: '+key)
    pins = {str(p):sha(p) for p in sources}; rows={}; nested={}
    for n in (16,32,64):
      for shape in ('control','shape'):
        name=f'{shape}_n{n}'; x,cells,ii,targets=get_start(shape,n); model=make(x,cells,ii,targets)
        a=arrays(model,x); mat=a['metric']; edges=model._edge_faces[0]
        tri=x[model.physical_faces]; surface=float((np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2).sum())
        perimeter=float(np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1).sum())
        eig=float(eigsh(mat,k=1,which='SA',return_eigenvectors=False,tol=1e-8)[0])
        kkt=a['gradient']-np.einsum('k,kij->ij',a['multipliers'],a['volume_gradients'])+(mat@a['velocity'])/model.mobility
        vr=np.einsum('kij,ij->k',a['volume_gradients'],a['velocity']); rate=float(np.sum(a['gradient']*a['velocity']))
        gates=dict(positive=eig>0, finite=np.isfinite(mat.data).all() and np.isfinite(a['velocity']).all(),
          symmetric=np.max(np.abs((mat-mat.T).data),initial=0)<=1e-12*max(1.,np.max(np.abs(mat.data))), translation=abs(float(mat.sum())-surface-.2*perimeter)<=1e-12*max(1.,surface+.2*perimeter),
          kkt=np.max(abs(kkt))<=1e-10*max(1.,np.max(abs(a['gradient']))),
          tangency=np.max(abs(vr))<=1e-10*max(1.,np.linalg.norm(a['volume_gradients'])*np.linalg.norm(a['velocity'])),
          energy=abs(rate+a['dissipation'])<=1e-10*max(1.,abs(rate),abs(a['dissipation'])))
        path=out/(name+'.npz')
        with path.open('xb') as f:np.savez_compressed(f,vertices=x,cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,
          gradient=a['gradient'],volume_gradients=a['volume_gradients'],velocity=a['velocity'],multipliers=a['multipliers'],
          metric_data=mat.data,metric_indices=mat.indices,metric_indptr=mat.indptr,metric_shape=mat.shape)
        rows[name]=dict(gates=gates,minimum_eigenvalue=eig,area=surface,perimeter=perimeter,
          dissipation=a['dissipation'],energy_rate=rate,arrays_sha=sha(path))
        if n==16:
          y,fc,fi,edges_ref=uniform_refine(x,cells,ii); P=prolongation(len(x),len(y),edges_ref)
          b=arrays(make(y,fc,fi,targets),y)
          errs={k:normerr(a[k].toarray(),(P.T@b[k]@P).toarray()) for k in ('area','line','metric')}
          errs.update(energy_gradient=normerr(a['gradient'],P.T@b['gradient']),
                      volume_gradient=max(normerr(u,P.T@v) for u,v in zip(a['volume_gradients'],b['volume_gradients'])))
          nested[shape]=dict(errors=errs,passed=all(errs[k]<=1e-12 for k in ('area','line','metric')) and errs['energy_gradient']<=1e-10 and errs['volume_gradient']<=1e-10)
        print(name, all(gates.values()), flush=True)
    after={p:sha(p) for p in pins}
    result=dict(pins_before=pins,pins_after=after,cases=rows,nested=nested,
      static_passed=pins==after and all(all(v['gates'].values()) for v in rows.values()) and all(v['passed'] for v in nested.values()))
    (out/'result.json').write_text(json.dumps(clean(result),indent=2,sort_keys=True,allow_nan=False)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
