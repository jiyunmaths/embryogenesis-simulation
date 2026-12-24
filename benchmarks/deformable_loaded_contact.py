"""Registered fixed-bond, force-loaded, one-way passive transport precursor."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import traceback
import numpy as np

from benchmarks.rim_graded_subdivision import audit, quality
from embryo.deformable_loaded_contact import load_shape, load, flow, exchange
from embryo.rim_consistent_metric import ConsistentMetricDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-matched-clock-v1')
AUDIT = ROOT/'archive/study-reviews/2026-11-15-rim-consistent-matched-clock/panel-independent-reconciliation.json'
H = 1/128

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_json(path, value):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    tmp.replace(path)

def area(x, faces):
    p = x[faces]
    return float(np.linalg.norm(np.cross(p[:,1]-p[:,0], p[:,2]-p[:,0]), axis=1).sum()/2)

def one(n, den, enabled, out, pins):
    name=f'load{int(enabled)}_n{n}_dt{den}'; started=time.monotonic()
    path=SOURCE/f'control_n{n}_dt16384.npz'
    with np.load(path, allow_pickle=False) as z:
        x=z['states'][0].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
        patch=z['interface_faces'].copy(); targets=z['target_volumes'].copy()
    model=ConsistentMetricDoublet(x,cells,patch,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,
        mobility=.05,target_volumes=targets,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    b=load_shape(cells,len(x)); rim=np.unique(model._edge_faces[0]); count=den//128
    volumes=np.r_[targets,4.]; amounts=np.array([1.,.2,.3])*volumes; uniform=.4*volumes
    records=[]; states=[]; clocks=[]; energies=[]; areas=[]; velocities=[]; multipliers=[]; volume_frames=[]
    work=[0.]; diss=[0.]; amount_frames=[amounts.copy()]; uniform_frames=[uniform.copy()]; flux=[0.]; quality_frames=[]; audit_frames=[]; kkt=[]; tangency=[]
    issue=None
    def save():
        file=out/(name+'.npz'); temp=out/(name+'.tmp')
        with temp.open('wb') as f:
            np.savez_compressed(f,states=np.array(states),times=np.array(clocks),energies=np.array(energies),areas=np.array(areas),
                velocities=np.array(velocities),multipliers=np.array(multipliers),volumes=np.array(volume_frames),
                work=np.array(work),dissipation=np.array(diss),amounts=np.array(amount_frames),uniform_amounts=np.array(uniform_frames),flux=np.array(flux),
                quality=np.array(quality_frames),embedded=np.array(audit_frames),kkt=np.array(kkt),tangent=np.array(tangency),
                cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=patch,target_volumes=targets,load_gradient=b,rim=rim)
        temp.replace(file)
    for step in range(count+1):
        t=step/den
        try:
            info=flow(model,x,b,load(t,H,enabled)); area_now=area(x,patch)
            mesh=audit(x,cells,patch); qmin=float(np.min(quality(x,patch)))
            states.append(x.copy());clocks.append(t);energies.append(info['energy']);areas.append(area_now)
            velocities.append(info['velocity'].copy());multipliers.append(info['multipliers'].copy());volume_frames.append(info['volumes'].copy())
            quality_frames.append([model.quality(x)['minimum_triangle_quality'],qmin]);audit_frames.append(mesh['passed'])
            kkt.append(info['kkt']); tangency.append(info['tangent'])
            if not mesh['passed'] or qmin<.5: raise FloatingPointError('saved-frame mesh audit failed')
            if step==count: break
            if time.monotonic()-started>=300: raise TimeoutError('300s per case, checked at step boundary')
            y, retract=model.retract_volumes(x+info['velocity']/den)
            future=flow(model,y,b,load((step+1)/den,H,enabled))
            next_area=area(y,patch); dt=1/den
            work.append(work[-1]+load((step+.5)/den,H,enabled)*float(np.sum(b*(y-x))))
            diss.append(diss[-1]+dt*(info['dissipation']+future['dissipation'])/2)
            updated=exchange(amounts,volumes,dt*(area_now+next_area)/2)
            uniform=exchange(uniform,volumes,dt*(area_now+next_area)/2);uniform_frames.append(uniform.copy())
            flux.append(flux[-1]+float(amounts[0]-updated[0])); amounts=updated; amount_frames.append(amounts.copy())
            records.append(retract);x=y
            if step%16==15:
                save();write_json(out/(name+'.progress.json'),{'step':step+1,'total':count,'elapsed':time.monotonic()-started})
        except Exception as exc:
            issue=f'{type(exc).__name__}: {exc}'
            break
    save()
    # Save partial arrays too; an interrupted/incomplete path never passes.
    z=np.load(out/(name+'.npz'),allow_pickle=False)
    energies=np.asarray(energies);vols=np.asarray(volume_frames);areas=np.asarray(areas)
    completed=len(clocks)==count+1 and issue is None
    balance=energies-np.asarray(work[:len(energies)])+np.asarray(diss[:len(energies)])-energies[0]
    amounts_np=np.asarray(amount_frames)
    volume_bound=.2*float(np.max(areas))*H*.8*float(np.max(abs((1/vols[:,0]+1/vols[:,1])-(1/targets[0]+1/targets[1]))))
    flux_resid=max(float(np.max(abs(amounts_np[:,0]-(amount_frames[0][0]-np.array(flux))))),
                   float(np.max(abs(amounts_np[:,1]-(amount_frames[0][1]+np.array(flux))))))
    gates={'complete':completed,'clock':completed and all(clocks[i]==i/den for i in range(len(clocks))),
      'embedded':bool(all(audit_frames)),'quality':bool(np.min(quality_frames)>=.15 and np.min(np.array(quality_frames)[:,1])>=.5),
      'volume':bool(np.max(abs(vols/targets-1))<=1e-10),'rate_coefficient_bound':volume_bound<=1e-10,
      'kkt':max(kkt)<=1e-10,'tangent':max(tangency)<=1e-10,
      'energy':float(np.max(abs(balance)))<=1e-6,'dissipation':diss[-1]>0,'work':not enabled or abs(work[-1])>1e-10,
      'finite_nonnegative':bool(np.isfinite(z['states']).all() and np.isfinite(amounts_np).all() and np.min(amounts_np)>=-1e-12),
      'conservation':float(np.max(abs(amounts_np.sum(axis=1)-sum(amount_frames[0]))))<=1e-10,'flux':flux_resid<=1e-10,
      'medium':bool(np.all(amounts_np[:,2]==amount_frames[0][2])),
      'uniform':bool(np.max(abs(np.asarray(uniform_frames)/volumes-.4))<=1e-10)}
    row={'issue':issue,'gates':gates,'energy_residual':float(np.max(abs(balance))),'work':work[-1],
      'dissipation':diss[-1],'area_initial':float(areas[0]),'area_final':float(areas[-1]),
      'final_amounts':amounts.tolist(),'rate_coefficient_bound':volume_bound,'elapsed':time.monotonic()-started,
      'steps':len(clocks)-1,'sha256':sha(out/(name+'.npz')),'records':records}
    z.close();write_json(out/(name+'.json'),row);print(name, json.dumps(gates), flush=True)
    return row

def run(output):
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    source=json.loads((SOURCE/'result.json').read_text()); audited=json.loads(AUDIT.read_text())
    if not source['passed'] or not audited['independently_passed'] or audited['producer_sha256']!=sha(SOURCE/'result.json'):
        raise ValueError('source independent audit missing or mismatched')
    paths=[Path(__file__).resolve(),ROOT/'docs/deformable_loaded_contact_protocol.md',ROOT/'embryo/deformable_loaded_contact.py',
      ROOT/'embryo/rim_consistent_metric.py',ROOT/'embryo/rim_line_friction.py',ROOT/'embryo/vertex_mechanics_budgeted.py',
      ROOT/'embryo/vertex_mechanics_fast.py',ROOT/'embryo/vertex_doublet.py',ROOT/'benchmarks/rim_graded_subdivision.py',
      ROOT/'embryo/curved_contact_mesh_audit.py',ROOT/'embryo/vertex_intersection.py',Path(BROADPHASE_PATH),SOURCE/'result.json',AUDIT]
    for n in (16,32):
        label=f'control_n{n}_dt16384'; p=SOURCE/(label+'.npz')
        if sha(p)!=source['cases'][label]['states_sha']:raise ValueError('source path mismatch')
        paths.append(p)
    pins={str(p):sha(p) for p in paths}; rows={};errors={}
    for n in (16,32):
        for den in (8192,16384):
            for enabled in (False,True):
                name=f'load{int(enabled)}_n{n}_dt{den}'
                try:rows[name]=one(n,den,enabled,out,pins)
                except Exception as exc:errors[name]={'message':str(exc),'traceback':traceback.format_exc()}
                write_json(out/'progress.json',{'cases':rows,'errors':errors})
    pairs={}
    for n in (16,32):
        for den in (8192,16384):
            k=f'{n}_{den}'; a=rows.get(f'load0_n{n}_dt{den}');b=rows.get(f'load1_n{n}_dt{den}')
            if not a or not b or not a['gates']['complete'] or not b['gates']['complete']:continue
            with np.load(out/f'load0_n{n}_dt{den}.npz') as u, np.load(out/f'load1_n{n}_dt{den}.npz') as v:
                rim=u['rim']; response=(b['area_final']-a['area_final'])/a['area_initial']
                displacement=float(np.sqrt(np.mean(np.sum((v['states'][-1,rim]-u['states'][-1,rim])**2,axis=1))))
            pairs[k]={'response':response,'rim_rms':displacement,'passed':bool(abs(response)>=1e-7 and displacement>=1e-6)}
    checks={}
    for n in (16,32):
        if all(f'{n}_{d}' in pairs for d in (8192,16384)):
            error=abs(pairs[f'{n}_8192']['response']-pairs[f'{n}_16384']['response'])
            checks[f'time_{n}']={'difference':error,'passed':error<=1e-5}
    for den in (8192,16384):
        if all(f'{n}_{den}' in pairs for n in (16,32)):
            a,b=(pairs[f'{n}_{den}']['response'] for n in (16,32));smaller=min(abs(a),abs(b));rel=abs(a-b)/smaller if smaller else None
            checks[f'space_{den}']={'relative_difference':rel,'same_sign':a*b>0,'passed':bool(smaller>=1e-7 and a*b>0 and rel<=.5)}
    after={p:sha(p) for p in pins}; result={'pins_before':pins,'pins_after':after,'cases':rows,'errors':errors,'pairs':pairs,'checks':checks}
    result['passed']=bool(after==pins and not errors and len(rows)==8 and len(pairs)==4 and len(checks)==4 and all(all(r['gates'].values()) for r in rows.values()) and all(p['passed'] for p in pairs.values()) and all(c['passed'] for c in checks.values()))
    write_json(out/'result.json',result)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',required=True);args=parser.parse_args();run(args.output)
