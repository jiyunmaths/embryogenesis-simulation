"""Registered static stage of finite contact-rim friction investigation."""
import argparse
import json
from pathlib import Path
import numpy as np

from benchmarks.rim_moving_balanced_cap import clean, sha
from benchmarks.rim_n64_clock import factors
from embryo.rim_line_friction import LineFrictionDoublet
from embryo.vertex_mechanics_budgeted import VertexDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

ROOT=Path(__file__).resolve().parents[1]
OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
REVIEW=ROOT/'archive/study-reviews/2026-11-15-smooth-young/rim-decomposition-final-independent-audit-20261115.json'
LENGTHS=(0.,.05,.2)
SOURCES=[ROOT/p for p in ('docs/rim_line_friction_protocol.md','benchmarks/rim_line_friction_static.py',
 'embryo/rim_line_friction.py','benchmarks/rim_n64_clock.py','benchmarks/rim_moving_balanced_cap.py',
 'benchmarks/rim_case_journal.py','benchmarks/rim_young_force_diagnostic.py',
 'benchmarks/rim_graded_subdivision.py','embryo/vertex_mechanics_budgeted.py','embryo/vertex_mechanics_fast.py',
 'embryo/vertex_doublet.py','embryo/rim_force_balance.py','embryo/curved_contact_mesh_audit.py',
 'embryo/vertex_intersection.py','tests/test_rim_line_friction.py')]+[BROADPHASE_PATH,REVIEW,OLD/'result.json']


def values(model,x):
    energy,g=model.energy_gradient(x);vol,vg=model.volumes_and_gradients(x)
    velocity,info=model.velocity(x);area=super(LineFrictionDoublet,model).metric_weights(x)
    line=model.line_weights(x);metric=model.metric_weights(x)
    residual=g-np.einsum('k,kij->ij',info['multipliers'],vg)
    return dict(energy=energy,gradient=g,volumes=vol,volume_gradients=vg,velocity=velocity,
      area_weights=area,line_weights=line,metric_weights=metric,multipliers=info['multipliers'],
      constrained_force=-residual,nodal_dissipation=metric*np.sum(velocity**2,axis=1)/model.mobility,
      rim_edges=model._edge_faces[0])


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    previous=json.loads((OLD/'result.json').read_text());review=json.loads(REVIEW.read_text())
    if sha(OLD/'result.json')!=review['producer_sha256'] or not all(review['checks'].values()):
        raise ValueError('source assessment failed')
    inputs=[OLD/f'{shape}_n{n}_dt1024.npz' for n in (16,32,64) for shape in ('control','shape')]
    pins={str(p):sha(p) for p in SOURCES+inputs};result=dict(scope='static mechanics only',pins_before=pins,cases={})
    for n in (16,32,64):
      for shape in ('control','shape'):
        name=f'{shape}_n{n}_dt1024';path=OLD/(name+'.npz')
        if sha(path)!=previous['cases'][name]['states_sha'] or not review['cases'][name]['audit_passed']:
            raise ValueError('source input not audited: '+name)
        with np.load(path,allow_pickle=False) as z:
            x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];ii=z['interface_faces'].copy()
            targets=z['target_volumes'].copy();base=z['base_vertices'].copy();basevol=z['base_volumes'].copy()
        if not np.array_equal(x,base*factors(shape)):raise ValueError('source affine map mismatch')
        kwargs=dict(gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=targets,
             minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
        baseline=VertexDoublet(x,cells,ii,**kwargs); energy0,gradient0=baseline.energy_gradient(x);velocity0,_=baseline.velocity(x)
        for ell in LENGTHS:
            tag=f'{shape}_n{n}_ell{int(ell*100):03d}'
            model=LineFrictionDoublet(x,cells,ii,friction_length=ell,**kwargs)
            v=values(model,x);edges=v['rim_edges']; line=v['line_weights'];metric=v['metric_weights']
            perimeter=float(np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1).sum());rim=np.unique(edges)
            idx=np.setdiff1d(np.arange(len(x)),rim);diss=float(v['nodal_dissipation'].sum())
            rate=float(np.sum(v['gradient']*v['velocity']));vr=np.einsum('kij,ij->k',v['volume_gradients'],v['velocity'])
            kkt=v['constrained_force']-metric[:,None]*v['velocity']/model.mobility
            checks=dict(finite=all(np.all(np.isfinite(z)) for z in v.values()),positive_metric=np.all(metric>0),
              perimeter=abs(line.sum()-perimeter)<=1e-12*perimeter,nonrim=np.all(line[idx]==0),
              force_unchanged=np.array_equal(v['gradient'],gradient0) and v['energy']==energy0,
              tangency=np.max(abs(vr))/max(1.,np.linalg.norm(v['volume_gradients'])*np.linalg.norm(v['velocity']))<=1e-10,
              kkt=np.max(abs(kkt))/max(1.,np.max(abs(v['gradient'])))<=1e-10,
              energy_identity=abs(rate+diss)/max(1.,abs(rate),abs(diss))<=1e-10,
              baseline=(ell!=0 or (np.max(abs(metric-baseline.metric_weights(x)))<=1e-12 and np.max(abs(v['velocity']-velocity0))<=1e-12)),
              affine_volume=np.max(abs((targets/basevol)/np.prod(factors(shape))-1))<=1e-12)
            outpath=out/(tag+'.npz')
            with outpath.open('xb') as f:np.savez_compressed(f,vertices=x,cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,friction_length=ell,**v)
            result['cases'][tag]=clean(dict(checks=checks,arrays_sha=sha(outpath),input_sha=sha(path),perimeter=perimeter,
                 energy=v['energy'],dissipation=diss,energy_rate=rate,max_volume_rate=np.max(abs(vr)),
                 initial_area_rate=float(np.sum(__import__('embryo.vertex_doublet',fromlist=['triangle_areas_gradients']).triangle_areas_gradients(x,ii)[1]*v['velocity'])/sum(previous['cases'][name]['audits'][0]['interface_areas'].values()))))
            print(tag,'passed',all(checks.values()),flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=result['pins_after']==pins
    result['static_passed']=bool(result['pins_unchanged'] and len(result['cases'])==18 and all(all(c['checks'].values()) for c in result['cases'].values()))
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
