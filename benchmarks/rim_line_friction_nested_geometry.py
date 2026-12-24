"""Registered exact-facet refinement control for line-friction doublets."""
from fractions import Fraction
from pathlib import Path
import argparse, json, time, traceback
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from benchmarks.rim_force_metric_diagnostic import prolongation, constrained, normerr
from benchmarks.rim_uniform_refinement import uniform_refine
from benchmarks.rim_graded_subdivision import audit, quality
from benchmarks.rim_line_friction_moving import frames, effect_pair
from benchmarks.rim_line_friction_static import values
from benchmarks.rim_moving_balanced_cap import clean, sha
from benchmarks.rim_n64_clock import frame_area, frame_energy
from benchmarks.rim_case_journal import DurableCase, _atomic_write
from embryo.vertex_doublet import triangle_areas_gradients
from embryo.rim_line_friction import LineFrictionDoublet

ROOT=Path(__file__).resolve().parents[1]
PREV=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-moving-v2')
REVIEW=ROOT/'archive/study-reviews/2026-11-15-rim-line-friction/rim-line-friction-moving-final-independent-20261115.json'
PROTOCOL=ROOT/'docs/rim_line_friction_nested_geometry_protocol.md'
SOURCES=[PROTOCOL,Path(__file__).resolve(),ROOT/'benchmarks/rim_uniform_refinement.py',ROOT/'benchmarks/rim_force_metric_diagnostic.py',ROOT/'benchmarks/rim_line_friction_moving.py',ROOT/'benchmarks/rim_line_friction_static.py',ROOT/'embryo/rim_line_friction.py',ROOT/'embryo/vertex_mechanics_budgeted.py',ROOT/'embryo/vertex_mechanics_fast.py',ROOT/'embryo/vertex_doublet.py',REVIEW,PREV/'result.json']
H=Fraction(1,128)


def make(x,cells,ii,targets):
    return LineFrictionDoublet(x,cells,ii,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=targets,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)


def get_start(shape,n):
    with np.load(PREV/f'{shape}_n{n}_dt1024.npz',allow_pickle=False) as z:
        return (z['states'][0].copy(),[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()],z['interface_faces'].copy(),z['target_volumes'].copy())


def snap(model,x,ii):
    v=values(model,x);A,ag=triangle_areas_gradients(x,ii)
    return dict(v=v,area=float(A.sum()),area_rate=float(np.sum(ag*v['velocity'])/A.sum()),perimeter=float(v['line_weights'].sum()),diss=float(v['nodal_dissipation'].sum()))


def static(shape):
    x,cells,ii,targets=get_start(shape,16);y,fc,fi,edges=uniform_refine(x,cells,ii)
    P=prolongation(len(x),len(y),edges);a=snap(make(x,cells,ii,targets),x,ii);b=snap(make(y,fc,fi,targets),y,fi)
    va,vb=a['v'],b['v'];mat=(P.T@diags(vb['metric_weights'])@P).tocsc();factor=splu(mat)
    restricted=constrained(P.T@vb['gradient'],np.array([P.T@z for z in vb['volume_gradients']]),factor.solve)
    area_f, area_gradient_f=triangle_areas_gradients(y,fi)
    restricted_area_rate=float(np.sum(area_gradient_f*(P@restricted['velocity']))/sum(area_f))
    projected_start=get_start(shape,32)
    projected=snap(make(*projected_start),projected_start[0],projected_start[2])
    err=lambda p,q:abs(p-q)/max(abs(p),abs(q),1e-30)
    gates=dict(vertex=np.max(abs(P@x-y))<=1e-13,energy=err(va['energy'],vb['energy'])<=1e-12,area=err(a['area'],b['area'])<=1e-12,volume=normerr(va['volumes'],vb['volumes'])<=1e-12,gradient=normerr(va['gradient'],P.T@vb['gradient'])<=1e-10,volume_gradients=max(normerr(z,P.T@w) for z,w in zip(va['volume_gradients'],vb['volume_gradients']))<=1e-10,perimeter=err(a['perimeter'],b['perimeter'])<=1e-12,metric_sum=err(sum(va['metric_weights']),sum(vb['metric_weights']))<=1e-12,energy_order=a['diss']<=restricted['rate']+1e-10*max(1.,abs(restricted['rate'])) and restricted['rate']<=b['diss']+1e-10*max(1.,abs(b['diss'])),finite=all(np.isfinite(q) for q in (a['diss'],b['diss'],restricted['rate'])))
    row=dict(gates=gates,vertex_error=float(np.max(abs(P@x-y))),energy_gradient_error=normerr(va['gradient'],P.T@vb['gradient']),volume_gradient_error=max(normerr(z,P.T@w) for z,w in zip(va['volume_gradients'],vb['volume_gradients'])),coarse=dict(energy=va['energy'],volume=va['volumes'],area=a['area'],perimeter=a['perimeter'],rate=a['area_rate'],diss=a['diss']),nested=dict(energy=vb['energy'],volume=vb['volumes'],area=b['area'],perimeter=b['perimeter'],rate=b['area_rate'],diss=b['diss'],restricted_diss=restricted['rate'],restricted_rate=restricted_area_rate),independent32=dict(energy=projected['v']['energy'],volume=projected['v']['volumes'],area=projected['area'],perimeter=projected['perimeter'],rate=projected['area_rate'],diss=projected['diss']))
    arrays=dict(vertices=y,cell_faces_0=fc[0],cell_faces_1=fc[1],interface_faces=fi,target_volumes=targets,coarse_vertices=x,restricted_velocity=restricted['velocity'],restricted_multipliers=restricted['pressure'],**{f'coarse_{k}':va[k] for k in ('gradient','volume_gradients','velocity','constrained_force','multipliers','area_weights','line_weights','metric_weights','nodal_dissipation')},**{f'nested_{k}':vb[k] for k in ('gradient','volume_gradients','velocity','constrained_force','multipliers','area_weights','line_weights','metric_weights','nodal_dissipation')})
    return clean(row),arrays


def one(shape,den,out,pins):
    name=f'{shape}_nested_dt{den}';t0=time.monotonic()
    x,cells,ii,targets=get_start(shape,16);x,cells,ii,_=uniform_refine(x,cells,ii)
    with DurableCase(out,name,metadata=dict(shape=shape,dt_den=den,ell=.2,pins=pins)) as journal:
        model=make(x,cells,ii,targets);clock=Fraction(0);states=[x.copy()];clocks=[clock];forces=[frames(model,x)];records=[];attempts=[];audits=[];issue=None
        def checkpoint(stage):
            journal.checkpoint(stage,arrays=dict(state=states[-1],time=float(clock),clock_numerator=str(clock.numerator),clock_denominator=str(clock.denominator),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,**forces[-1]),progress=clean(dict(clock=str(clock),records=records,attempts=attempts,audits=audits,issue=issue,elapsed_seconds=time.monotonic()-t0)))
        checkpoint('initial_unaudited');journal.mark('initial_frame_audit');audits.append(audit(x,cells,ii));diskq=float(np.min(quality(x,ii)))
        if not audits[-1]['passed'] or diskq<.5:issue='initial mesh gate failed'
        checkpoint('audited')
        while not issue and clock<H:
            if len(records)>=256 or time.monotonic()-t0>=300:issue='resource limit';break
            requested=min(Fraction(1,den),H-clock);req=float(requested)
            if Fraction.from_float(req)>requested:req=np.nextafter(req,0.)
            journal.mark('step')
            try:y,r=model.step(states[-1],req)
            except Exception as exc:attempts.extend(clean(getattr(exc,'attempts',[])));issue=type(exc).__name__+': '+str(exc);break
            actual=Fraction.from_float(float(r['accepted_dt']))
            if actual<=0 or actual>requested:issue='invalid accepted step';break
            clock+=actual;attempts.extend(clean(r.pop('attempts')));records.append(clean(r));states.append(y.copy());clocks.append(clock);forces.append(frames(model,y))
            checkpoint('accepted_unaudited');journal.mark('frame_audit');audits.append(audit(y,cells,ii))
            if not audits[-1]['passed']:issue='accepted frame failed mesh audit'
            checkpoint('audited')
        E0=frame_energy(audits[0]);Ef=frame_energy(audits[-1]);A0=frame_area(audits[0]);Af=frame_area(audits[-1])
        gates=dict(completed=clock==H and not issue,embedded=all(z['passed'] for z in audits),disk_quality=diskq>=.5,quality=all(z['minimum_triangle_quality']>=.15 for z in records),volume=all(z['maximum_volume_relative_error']<=1e-10 for z in records),energy=all(z['energy_change']<=1e-11 for z in records),accounting=all(z['energy_accounting_defect']<=z['energy_accounting_tolerance'] for z in records),finite=np.isfinite(states).all() and all(all(np.isfinite(q).all() for q in f.values()) for f in forces),clock_all=all(r['accepted_dt']==1/den for r in records))
        row=clean(dict(gates=gates,issue=issue,clock=str(clock),initial_disk_quality=diskq,initial_energy=E0,final_energy=Ef,initial_area=A0,final_area=Af,energy_loss_fraction=(E0-Ef)/E0,area_change_fraction=(Af-A0)/A0,records=records,attempts=attempts,audits=audits,elapsed_seconds=time.monotonic()-t0))
        path=out/(name+'.npz');_atomic_write(path,lambda f:np.savez_compressed(f,states=np.asarray(states),times=np.array([float(c) for c in clocks]),clock_numerators=np.array([str(c.numerator) for c in clocks]),clock_denominators=np.array([str(c.denominator) for c in clocks]),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,**{k:np.asarray([v[k] for v in forces]) for k in forces[0]}))
        row['states_sha']=sha(path);journal.finish(gates={k:bool(v) for k,v in gates.items()},progress=dict(result=row));return row


def run(out, static_dir=None, static_audit=None):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    prev=json.loads((PREV/'result.json').read_text());review=json.loads(REVIEW.read_text())
    if review['producer_sha256']!=sha(PREV/'result.json') or not all(review['checks'].values()):raise ValueError('prior independent audit failed')
    paths=SOURCES+[PREV/f'{s}_n{n}_dt{d}.npz' for n in (16,32) for s in ('control','shape') for d in (512,1024)]
    base_pins={str(p):sha(p) for p in paths}
    if static_dir is not None:
        if static_audit is None:raise ValueError('independent static audit required')
        paths += [Path(static_dir)/'static.json',Path(static_dir)/'static_control.npz',Path(static_dir)/'static_shape.npz',Path(static_audit)]
    pins={str(p):sha(p) for p in paths}
    for n in (16,32):
      for s in ('control','shape'):
       for d in (512,1024):
        key=f'{s}_n{n}_dt{d}'
        if prev['cases'][key]['states_sha']!=sha(PREV/(key+'.npz')) or not all(prev['cases'][key]['gates'].values()):raise ValueError('bad source '+key)
    result=dict(scope='exact nested faceted doublet, fixed contact, no chemistry or division',pins_before=pins,static={},cases={},errors={})
    for s in ('control','shape'):
        row,arr=static(s);path=out/f'static_{s}.npz';_atomic_write(path,lambda f:np.savez_compressed(f,**arr));row['arrays_sha']=sha(path);result['static'][s]=row
    result['static_passed']=all(all(z['gates'].values()) for z in result['static'].values())
    (out/'static.json').write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n')
    if static_dir is None:
        return
    if static_audit is None:raise ValueError('independent static audit required')
    independent=json.loads(Path(static_audit).read_text()); pinned=Path(static_dir)/'static.json'
    if not independent['passed'] or independent['producer_sha256']!=sha(pinned):raise ValueError('independent static audit failed')
    priorstatic=json.loads(pinned.read_text())
    if priorstatic['pins_before']!=base_pins or not priorstatic['static_passed'] or any(priorstatic['static'][s]['arrays_sha']!=result['static'][s]['arrays_sha'] for s in ('control','shape')):raise ValueError('static replay or scientific input pin failed')
    if result['static_passed']:
      for s in ('control','shape'):
       for d in (512,1024):
        key=f'{s}_nested_dt{d}'
        try:result['cases'][key]=one(s,d,out,pins)
        except Exception as e:result['errors'][key]=dict(type=type(e).__name__,message=str(e),traceback=traceback.format_exc())
        (out/'progress.json').write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');print(key,'error' if key in result['errors'] else result['cases'][key]['gates'],flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=pins==result['pins_after']
    cases=result['cases'];cmp={}
    if len(cases)==4 and all(all(q['gates'].values()) for q in cases.values()):
      nested={d:cases[f'shape_nested_dt{d}']['area_change_fraction']-cases[f'control_nested_dt{d}']['area_change_fraction'] for d in (512,1024)}
      timebranches={s:dict(area=abs(cases[f'{s}_nested_dt512']['area_change_fraction']-cases[f'{s}_nested_dt1024']['area_change_fraction']),energy=abs(cases[f'{s}_nested_dt512']['energy_loss_fraction']-cases[f'{s}_nested_dt1024']['energy_loss_fraction'])) for s in ('control','shape')}
      fine=nested[1024];coarse=prev['cases']['shape_n16_dt1024']['area_change_fraction']-prev['cases']['control_n16_dt1024']['area_change_fraction'];projected=prev['cases']['shape_n32_dt1024']['area_change_fraction']-prev['cases']['control_n32_dt1024']['area_change_fraction'];total=projected-coarse
      qualified=effect_pair(nested[512],fine)['passed'] and all(z['area']<=1e-5 and z['energy']<=1e-6 for z in timebranches.values()) and min(abs(coarse),abs(projected),abs(nested[512]),abs(nested[1024]))>1e-6 and abs(total)>=1e-6
      cmp=dict(coarse=coarse,nested=nested,independent32=projected,time_effect=effect_pair(nested[512],fine),time_branches=timebranches,total_difference=total,nested_minus_coarse=fine-coarse,independent_minus_nested=projected-fine,nested_fraction=abs(fine-coarse)/abs(total) if total else None,independent_fraction=abs(projected-fine)/abs(total) if total else None,resolved=bool(qualified))
    result['comparison']=cmp
    result['complete']=bool(result['pins_unchanged'] and result['static_passed'] and not result['errors'] and len(cases)==4 and all(all(q['gates'].values()) for q in cases.values()))
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--static-dir');p.add_argument('--static-audit');args=p.parse_args();run(args.output,args.static_dir,args.static_audit)
