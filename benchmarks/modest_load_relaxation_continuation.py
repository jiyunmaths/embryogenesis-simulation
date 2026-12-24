"""Checkpoint continuation of the modest-load fixed-bond pilot."""
import argparse
import json
import resource
import sys
import time
from pathlib import Path
import numpy as np

import benchmarks.deformable_gap_midpoint as old
from benchmarks.deformable_loaded_contact import ROOT, SOURCE, sha, area
from benchmarks.rim_graded_subdivision import audit, quality
from embryo.deformable_gap_midpoint import bonded_midpoint_step
from embryo.fixed_iteration_retraction import retract_two_updates
from embryo.reporting import write_json
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

H = 1/4
START = 1/16
RAMP = 1/128
DENS = (8192, 16384)
NEAR_RELEASE = 1.0
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-midpoint-panel-v1')
AUDIT = ROOT/'archive/study-reviews/2026-11-16-fixed-iteration-midpoint/independent-audit.json'
PILOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/modest-load-relaxation-v1')
PILOT_AUDIT = ROOT/'archive/study-reviews/2026-11-16-modest-load-relaxation/independent-audit.json'


def make_model():
    model, x, cells, patch, target = old.make_model(16)
    base = model.model
    def retract(vertices):
        xx, info = retract_two_updates(base, vertices)
        d = xx-vertices
        return xx, {'newton_iterations':info['iterations'], 'newton_backtracks':0,
                    'correction_norm':float(np.linalg.norm(d)),
                    'maximum_vertex_correction':float(np.max(np.linalg.norm(d,axis=1)))}
    base.retract_volumes = retract
    return model, x, cells, patch, target


def force(t, enabled):
    return 32*min(max(t/RAMP, 0.), 1.) if enabled else 0.


def run_case(out, den, enabled):
    label = f'load{int(enabled)}_dt{den}'
    started = time.monotonic()
    model,x,cells,patch,target=make_model(); base=model.model
    with np.load(PILOT/(label+'.npz')) as prior:
        x=prior['x'][-1].copy()
        initial_energy=float(prior['energy'][0]);initial_work=float(prior['work'][-1]);initial_dissipation=float(prior['dissipation'][-1])
        plateau_index=np.flatnonzero(np.isclose(prior['time'],RAMP,rtol=0,atol=1e-14))[0]
        plateau_speed=float(np.sqrt(np.mean(np.sum(prior['velocity'][plateau_index,:-1].reshape(-1,3)**2,axis=1))))
        initial_vertices=prior['x'][0].copy()
    frames=[]; mids=[]; reason=None
    def record(xx,t,w,d,embed):
        info=model.solve(xx,0.,force(t,enabled),True); q=base.quality(xx)
        embed_ok = bool(audit(xx,cells,patch)['passed']) if embed else None
        row=dict(x=xx.copy(),time=t,force=force(t,enabled),energy=info['energy'],area=area(xx,patch),
                 work=w,dissipation=d, velocity=info['velocity'].copy(), gradient=info['gradient'].copy(),
                 multipliers=info['multipliers'].copy(),volumes=info['volumes'].copy(),reaction=info['reaction'],
                 kkt=info['kkt'],tangent=info['constraint'],quality=q['minimum_triangle_quality'],
                 interface_quality=float(np.min(quality(xx,patch))), embedded_checked=embed,embedded=embed_ok if embed else True)
        frames.append(row)
        if not q['passed'] or row['interface_quality']<.5 or (embed and not embed_ok):raise FloatingPointError('sampled geometry guard')
        if row['reaction'] <= NEAR_RELEASE:raise FloatingPointError('sampled endpoint reaction at or below near-release screen: unresolved event interval')
    def save():
        if not frames:return
        data={k:np.asarray([f[k] for f in frames]) for k in frames[0]}
        if mids:data.update({f'mid_{k}':np.asarray([m[k] for m in mids]) for k in mids[0]})
        data.update(cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=patch,target_volumes=target,load_gradient=model.b,
                    initial_energy=initial_energy,initial_vertices=initial_vertices,plateau_speed=plateau_speed)
        temp=out/(label+'.tmp')
        with temp.open('wb') as f:np.savez_compressed(f,**data)
        temp.replace(out/(label+'.npz'))
    try:
        record(x,START,initial_work,initial_dissipation,True)
        for i in range(den//16,den//4):
            if time.monotonic()-started>=300:raise TimeoutError('300-second limit')
            t=i/den; h=1/den
            end,mid,first,info,hr,fr,w,d=bonded_midpoint_step(model,x,t,h,lambda s:force(s,enabled))
            mq=base.quality(mid)
            m=dict(x=mid.copy(),time=t+h/2,velocity=info['velocity'].copy(),gradient=info['gradient'].copy(),
                multipliers=info['multipliers'].copy(),reaction=info['reaction'],volumes=info['volumes'].copy(),
                energy=info['energy'],kkt=info['kkt'],tangent=info['constraint'],quality=mq['minimum_triangle_quality'],
                interface_quality=float(np.min(quality(mid,patch))),half_correction=hr['correction_norm'],
                half_vertex_correction=hr['maximum_vertex_correction'],half_newton_iterations=hr['newton_iterations'],
                full_correction=fr['correction_norm'],full_vertex_correction=fr['maximum_vertex_correction'],
                full_newton_iterations=fr['newton_iterations'],step_work=w,step_dissipation=d)
            mids.append(m)
            if not mq['passed'] or m['interface_quality']<.5:raise FloatingPointError('midpoint quality guard')
            if m['reaction'] <= NEAR_RELEASE:raise FloatingPointError('sampled midpoint reaction at or below near-release screen: unresolved event interval')
            x=end
            record(x,(i+1)/den,frames[-1]['work']+w,frames[-1]['dissipation']+d,(i+1)%16==0 or i+1==den//4)
            if (i+1)%64==0:
                save();write_json(out/(label+'.progress.json'),{'step':i+1-den//16,'total':den//4-den//16,'time':(i+1)/den,
                            'elapsed_seconds':time.monotonic()-started,'reaction':frames[-1]['reaction']})
    except Exception as exc:
        reason=f'{type(exc).__name__}: {exc}'
        # Preserve an explicit geometry check on the last accepted endpoint.
        if frames and not frames[-1]['embedded_checked']:
            frames[-1]['embedded_checked']=True
            try:frames[-1]['embedded']=bool(audit(frames[-1]['x'],cells,patch)['passed'])
            except Exception as audit_exc:
                frames[-1]['embedded']=False
                reason+=f'; final geometry audit: {type(audit_exc).__name__}: {audit_exc}'
    save()
    if not frames:return {'issue':reason,'gates':{'complete':False},'steps':0}
    z=np.load(out/(label+'.npz'))
    budget=z['energy']-initial_energy-z['work']+z['dissipation']
    complete=reason is None and len(z['time'])==den//4-den//16+1 and z['time'][-1]==H and len(z['mid_time'])==den//4-den//16
    gates={'complete':bool(complete),'clock':bool(np.allclose(np.diff(z['time']),1/den,atol=1e-14,rtol=0)),
           'finite':bool(all(np.isfinite(z[k]).all() for k in ('x','energy','area','work','dissipation','velocity','gradient','volumes','reaction','kkt','tangent')) and
             all(np.isfinite(z[k]).all() for k in ('mid_x','mid_gradient','mid_velocity','mid_reaction','mid_volumes','mid_kkt','mid_tangent','mid_step_work','mid_step_dissipation') if k in z.files)),
           'reaction':bool(z['reaction'].min()>NEAR_RELEASE and ('mid_reaction' not in z or z['mid_reaction'].min()>NEAR_RELEASE)),
           'volume':bool(max(np.max(abs(z['volumes']/target-1)),np.max(abs(z['mid_volumes']/target-1)) if 'mid_volumes' in z else 0)<=1e-10),
           'kkt':bool(max(z['kkt'].max(),z['tangent'].max(),z['mid_kkt'].max() if 'mid_kkt' in z else 0,z['mid_tangent'].max() if 'mid_tangent' in z else 0)<=1e-10),
           'quality':bool(z['quality'].min()>=.15 and z['interface_quality'].min()>=.5 and z['embedded'].all() and
              ('mid_quality' not in z or (z['mid_quality'].min()>=.15 and z['mid_interface_quality'].min()>=.5))),
           'budget':bool(np.max(abs(budget))<=1e-6)}
    plate=np.flatnonzero(np.isclose(z['time'],RAMP,rtol=0,atol=1e-14))
    speed=np.sqrt(np.mean(np.sum(z['velocity'][:,:-1].reshape(len(z['time']),-1,3)**2,axis=2),axis=1))
    q=np.einsum('tij,ij->t', z['x']-initial_vertices, z['load_gradient'])
    qdot=np.einsum('tij,ij->t',z['velocity'][:,:-1].reshape(len(z['time']),-1,3),z['load_gradient'])
    minimum_sampled=float(min(z['reaction'].min(),z['mid_reaction'].min() if 'mid_reaction' in z else z['reaction'].min()))
    result={'issue':reason,'gates':gates,'steps':len(z['time'])-1,'end_time':float(z['time'][-1]),
            'max_energy_residual':float(np.max(abs(budget))),'minimum_sampled_reaction':minimum_sampled,
            'end_speed_rms':float(speed[-1]),'end_reaction':float(z['reaction'][-1]),'end_area':float(z['area'][-1]),
            'plateau_start_speed_rms':plateau_speed,'end_speed_ratio':float(speed[-1]/plateau_speed) if plateau_speed>0 else None,
            'continuation_start_speed_rms':float(speed[0]),'continuation_start_reaction':float(z['reaction'][0]),
            'continuation_start_area':float(z['area'][0]),
            'end_8A_minus_F':float(8*z['area'][-1]-z['force'][-1]),'elapsed_seconds':time.monotonic()-started,
            'end_q_displacement':float(q[-1]),'end_q_velocity':float(qdot[-1]),
            'sha256':sha(out/(label+'.npz'))}
    if reason and 'near-release' in reason:
        left_index=-2 if 'endpoint reaction' in reason and len(z['time'])>1 else -1
        result['near_release_interval']={'left_endpoint_time':float(z['time'][left_index]),
            'left_endpoint_reaction':float(z['reaction'][left_index]),'last_endpoint_time':float(z['time'][-1]),
            'last_midpoint_time':float(z['mid_time'][-1]) if 'mid_time' in z else None,
            'last_endpoint_reaction':float(z['reaction'][-1]),
            'last_midpoint_reaction':float(z['mid_reaction'][-1]) if 'mid_reaction' in z else None,
            'threshold':NEAR_RELEASE,'status':'unresolved sampled screen'}
    if len(plate):
        j=int(plate[0]);result.update(plateau_start_speed_rms=float(speed[j]),
          end_speed_ratio=float(speed[-1]/speed[j]) if speed[j]>0 else None,
          plateau_start_reaction=float(z['reaction'][j]),plateau_start_area=float(z['area'][j]),
          plateau_start_q_velocity=float(qdot[j]))
    z.close();write_json(out/(label+'.json'),result);return result


def run(path):
    out=Path(path)
    qualification=json.loads((BASE/'result.json').read_text()); audit_report=json.loads(AUDIT.read_text())
    if not qualification.get('passed') or not audit_report.get('passed'):raise ValueError('prior qualification missing')
    pilot=json.loads((PILOT/'result.json').read_text()); pilot_audit=json.loads(PILOT_AUDIT.read_text())
    if not pilot.get('passed') or not pilot_audit.get('passed'):raise ValueError('pilot or independent audit did not pass')
    if pilot_audit.get('producer_result_sha256') != sha(PILOT/'result.json'):raise ValueError('independent audit does not match pilot result')
    if pilot.get('pins_before')!=pilot.get('pins_after') or any(sha(p)!=digest for p,digest in pilot['pins_before'].items()):raise ValueError('pilot source pins changed')
    for label, row in pilot['cases'].items():
        if sha(PILOT/(label+'.npz'))!=row['sha256']:raise ValueError('pilot checkpoint changed')
    sources=[Path(__file__).resolve(),ROOT/'docs/modest_load_relaxation_continuation_protocol.md',ROOT/'embryo/reporting.py',
      ROOT/'embryo/deformable_gap_midpoint.py',ROOT/'embryo/deformable_gap_contact.py',ROOT/'embryo/fixed_iteration_retraction.py',
      ROOT/'embryo/rim_consistent_metric.py',ROOT/'benchmarks/deformable_gap_midpoint.py',
      SOURCE/'control_n16_dt16384.npz',BASE/'result.json',AUDIT,Path(BROADPHASE_PATH),PILOT/'result.json',PILOT_AUDIT]
    sources.extend(PILOT/(label+'.npz') for label in pilot['cases'])
    # Pin the transitive, imported project sources rather than only wrappers.
    for name,module in tuple(sys.modules.items()):
        if name.startswith(('embryo.', 'benchmarks.')):
            filename=getattr(module,'__file__',None)
            if filename and Path(filename).is_file():sources.append(Path(filename).resolve())
    pins={str(p):sha(p) for p in sources}
    out.mkdir(parents=True,exist_ok=False)
    write_json(out/'registration.json',{'pins':pins,'horizon':H,'ramp':RAMP,'peak_force':32,'denominators':DENS})
    cases={}
    for den in DENS:
        for enabled in (False,True):
            label=f'load{int(enabled)}_dt{den}'
            cases[label]=run_case(out,den,enabled)
            write_json(out/'progress.json',{'cases':cases})
    comparison={}
    for enabled in (False,True):
        a=cases[f'load{int(enabled)}_dt{DENS[0]}'];b=cases[f'load{int(enabled)}_dt{DENS[1]}']
        if a['gates']['complete'] and b['gates']['complete']:
            with np.load(out/f'load{int(enabled)}_dt{DENS[0]}.npz') as z1,np.load(out/f'load{int(enabled)}_dt{DENS[1]}.npz') as z2:
                dx=float(np.max(abs(z1['x'][-1]-z2['x'][-1])))
                comparison[str(int(enabled))]={'endpoint_inf':dx,'reaction_diff':float(abs(z1['reaction'][-1]-z2['reaction'][-1])),
                    'area_diff':float(abs(z1['area'][-1]-z2['area'][-1])),'passed':dx<=1e-5}
    starts={}
    for label in cases:
        target=out/(label+'.npz');prior=PILOT/(label+'.npz')
        if target.exists():
            with np.load(target) as a,np.load(prior) as b:
                starts[label]=bool(np.array_equal(a['x'][0],b['x'][-1]) and a['time'][0]==b['time'][-1] and
                                   a['work'][0]==b['work'][-1] and a['dissipation'][0]==b['dissipation'][-1])
        else:starts[label]=False
    pins_after={p:sha(p) for p in pins}
    passed=bool(pins==pins_after and len(cases)==4 and len(comparison)==2 and all(starts.values()) and
                all(all(case['gates'].values()) for case in cases.values()) and all(v['passed'] for v in comparison.values()))
    write_json(out/'result.json',{'pins_before':pins,'pins_after':pins_after,'cases':cases,'comparison':comparison,'matched_starts':starts,'passed':passed})

if __name__=='__main__':
    limit=6*1024**3
    resource.setrlimit(resource.RLIMIT_AS,(limit,limit))
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
