"""Bounded fixed-bond midpoint refinement panel; no event transitions."""
import argparse
import json
import time
import traceback
from pathlib import Path
import numpy as np

from benchmarks.deformable_loaded_contact import ROOT, SOURCE, sha, write_json, area
from benchmarks.deformable_shared_gap_moving import STATIC, STATIC_AUDIT, STATIC_AUDITOR, force
from benchmarks.rim_graded_subdivision import audit, quality
from benchmarks.rim_moving_balanced_cap import clean
from embryo.deformable_loaded_contact import load_shape
from embryo.deformable_gap_contact import SharedShapeGap
from embryo.deformable_gap_midpoint import bonded_midpoint_step
from embryo.rim_consistent_metric import ConsistentMetricDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

H=1/128
DENS=(8192,16384,32768)


def make_model(n):
    with np.load(SOURCE/f'control_n{n}_dt16384.npz') as z:
        x=z['states'][0].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
        patch=z['interface_faces'].copy(); target=z['target_volumes'].copy()
    base=ConsistentMetricDoublet(x,cells,patch,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,mobility=.05,
        target_volumes=target,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    return SharedShapeGap(base,load_shape(cells,len(x))),x,cells,patch,target


def run_case(n,den,enabled,out):
    name=f'load{int(enabled)}_n{n}_dt{den}'; start=time.monotonic()
    model,x,cells,patch,target=make_model(n); base=model.model
    rim=np.unique(model.rim_edges); frames=[]; mids=[]; issue=None
    def record(xx,t,work,diss):
        info=model.solve(xx,0.,force(t,enabled),True)
        q=base.quality(xx); embedding=audit(xx,cells,patch)
        row=dict(x=xx.copy(),time=t,energy=info['energy'],area=area(xx,patch),work=work,dissipation=diss,
                 velocity=info['velocity'].copy(),gradient=info['gradient'].copy(),multipliers=info['multipliers'].copy(),
                 volumes=info['volumes'].copy(),reaction=info['reaction'],kkt=info['kkt'],tangent=info['constraint'],
                 quality=q['minimum_triangle_quality'],interface_quality=float(np.min(quality(xx,patch))),embedded=embedding['passed'])
        frames.append(row)
        if not q['passed'] or row['interface_quality']<.5 or not row['embedded']:raise FloatingPointError('geometry guard')
    def save():
        if not frames:return
        path=out/(name+'.npz');tmp=out/(name+'.tmp')
        data={k:np.asarray([f[k] for f in frames]) for k in frames[0]}
        if mids:data.update({f'mid_{k}':np.asarray([m[k] for m in mids]) for k in mids[0]})
        data.update(cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=patch,target_volumes=target,load_gradient=model.b,rim=rim)
        with tmp.open('wb') as f:np.savez_compressed(f,**data)
        tmp.replace(path)
    try:
        record(x,0.,0.,0.)
        for i in range(den//128):
            if time.monotonic()-start>=300:raise TimeoutError('300-second path limit at step boundary')
            t=i/den;h=1/den
            end,mid,first,info,hr,fr,w,d=bonded_midpoint_step(model,x,t,h,lambda s:force(s,enabled))
            mq=base.quality(mid)
            m=dict(x=mid.copy(),time=t+h/2,velocity=info['velocity'].copy(),gradient=info['gradient'].copy(),
                multipliers=info['multipliers'].copy(),reaction=info['reaction'],volumes=info['volumes'].copy(),
                energy=info['energy'],kkt=info['kkt'],tangent=info['constraint'],quality=mq['minimum_triangle_quality'],
                interface_quality=float(np.min(quality(mid,patch))),half_correction=hr['correction_norm'],
                half_vertex_correction=hr['maximum_vertex_correction'],half_newton_iterations=hr['newton_iterations'],
                half_newton_backtracks=hr['newton_backtracks'],full_correction=fr['correction_norm'],
                full_vertex_correction=fr['maximum_vertex_correction'],full_newton_iterations=fr['newton_iterations'],
                full_newton_backtracks=fr['newton_backtracks'],step_work=w,step_dissipation=d)
            if not mq['passed'] or m['interface_quality']<.5 or m['reaction']< -1e-10:
                raise FloatingPointError('midpoint quality or reaction guard')
            x=end;mids.append(m)
            record(x,(i+1)/den,frames[-1]['work']+w,frames[-1]['dissipation']+d)
            if (i+1)%16==0:
                save();write_json(out/(name+'.progress.json'),{'step':i+1,'total':den//128,'elapsed_seconds':time.monotonic()-start})
    except Exception as exc:
        issue=f'{type(exc).__name__}: {exc}'
    save()
    if not frames:raise RuntimeError(issue or 'no frames')
    with np.load(out/(name+'.npz')) as z:
        if 'mid_time' not in z:
            row={'issue':issue or 'no midpoint completed','gates':{'complete':False},'steps':0,
                 'elapsed_seconds':time.monotonic()-start,'sha256':sha(out/(name+'.npz'))}
            write_json(out/(name+'.json'),clean(row))
            return row
        budget=z['energy']-z['energy'][0]-z['work']+z['dissipation']
        complete=issue is None and len(z['time'])==den//128+1 and z['time'][-1]==H and len(z['mid_time'])==den//128
        gates={'complete':bool(complete), 'clock':bool(np.allclose(np.diff(z['time']),1/den,atol=1e-14,rtol=0)),
          'finite':bool(all(np.isfinite(z[k]).all() for k in ('x','mid_x','energy','mid_energy','work','dissipation'))),
          'reaction':bool(min(z['reaction'].min(),z['mid_reaction'].min())>=-1e-10),
          'volume':bool(max(np.max(abs(z['volumes']/target-1)),np.max(abs(z['mid_volumes']/target-1)))<=1e-10),
          'kkt':bool(max(z['kkt'].max(),z['mid_kkt'].max(),z['tangent'].max(),z['mid_tangent'].max())<=1e-10),
          'quality':bool(min(z['quality'].min(),z['mid_quality'].min())>=.15 and min(z['interface_quality'].min(),z['mid_interface_quality'].min())>=.5 and z['embedded'].all()),
          'budget':bool(np.max(abs(budget))<=1e-6)}
        row={'issue':issue,'gates':gates,'steps':len(z['time'])-1,'max_energy_residual':float(np.max(abs(budget))),
             'minimum_reaction':float(min(z['reaction'].min(),z['mid_reaction'].min())),
             'elapsed_seconds':time.monotonic()-start,'sha256':sha(out/(name+'.npz'))}
    write_json(out/(name+'.json'),clean(row)); print(name,json.dumps(row),flush=True)
    return row


def run(output):
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    st=json.loads((STATIC/'result.json').read_text());au=json.loads(STATIC_AUDIT.read_text())
    if not st['passed'] or not au['passed'] or au['errors'] or au['producer_sha256']!=sha(STATIC/'result.json') or au['auditor_sha256']!=sha(STATIC_AUDITOR):
        raise ValueError('static qualification missing or changed')
    if st['pins_before']!=st['pins_after'] or any(sha(p)!=h for p,h in st['pins_before'].items()):raise ValueError('static pins changed')
    paths=[Path(__file__).resolve(),ROOT/'docs/deformable_gap_midpoint_protocol.md',ROOT/'embryo/deformable_gap_midpoint.py',
      ROOT/'embryo/deformable_gap_contact.py',ROOT/'benchmarks/deformable_shared_gap_moving.py',ROOT/'benchmarks/deformable_loaded_contact.py',
      ROOT/'benchmarks/rim_graded_subdivision.py',ROOT/'embryo/curved_contact_mesh_audit.py',ROOT/'embryo/vertex_intersection.py',
      Path(BROADPHASE_PATH),STATIC/'result.json',STATIC_AUDIT,STATIC_AUDITOR]
    for n in (16,32):
        p=STATIC/f'static_n{n}.npz'
        if st['cases'][str(n)]['sha256']!=sha(p):raise ValueError('static arrays changed')
        paths.append(p)
    pins=dict(st['pins_before']);pins.update({str(p):sha(p) for p in paths});cases={};errors={}
    write_json(out/'registration.json',{'pins':pins,'clocks':DENS,'meshes':[16,32],'load':[0,1]})
    for n in (16,32):
        for den in DENS:
            for enabled in (False,True):
                name=f'load{int(enabled)}_n{n}_dt{den}'
                try:cases[name]=run_case(n,den,enabled,out)
                except Exception as exc:errors[name]={'message':str(exc),'traceback':traceback.format_exc()}
                write_json(out/'progress.json',clean({'cases':cases,'errors':errors}))
    refinements={};controls={}
    for n in (16,32):
      for enabled in (False,True):
        names=[f'load{int(enabled)}_n{n}_dt{d}' for d in DENS]
        if not all(s in cases and cases[s]['gates']['complete'] for s in names):continue
        zz=[np.load(out/(s+'.npz')) for s in names]
        e1=float(np.max(abs(zz[0]['x'][-1]-zz[1]['x'][-1])));e2=float(np.max(abs(zz[1]['x'][-1]-zz[2]['x'][-1])))
        ratio=e1/e2 if e2>1e-10 else None
        refinements[f'{n}_{int(enabled)}']={'e1':e1,'e2':e2,'ratio':ratio,'areas':[float(z['area'][-1]) for z in zz],
          'passed':bool(e2<=1e-5 and (ratio>=2 if ratio is not None else e1<=2e-10))}
        for z in zz:z.close()
      for den in DENS:
        names=[f'load{i}_n{n}_dt{den}' for i in (0,1)]
        if not all(s in cases and cases[s]['gates']['complete'] for s in names):continue
        with np.load(out/(names[0]+'.npz')) as a,np.load(out/(names[1]+'.npz')) as b:
            disp=float(np.sqrt(np.mean(np.sum((a['x'][-1,a['rim']]-b['x'][-1,a['rim']])**2,axis=1))))
            controls[f'{n}_{den}']={'rim_rms':disp,'matched':bool(np.array_equal(a['x'][0],b['x'][0])),
               'passed':bool(np.array_equal(a['x'][0],b['x'][0]) and disp>1e-7)}
    after={p:sha(p) for p in pins};result={'pins_before':pins,'pins_after':after,'cases':cases,'errors':errors,'refinements':refinements,'controls':controls}
    result['passed']=bool(pins==after and not errors and len(cases)==12 and len(refinements)==4 and len(controls)==6
      and all(all(r['gates'].values()) for r in cases.values()) and all(r['passed'] for r in refinements.values()) and all(r['passed'] for r in controls.values()))
    write_json(out/'result.json',clean(result))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
