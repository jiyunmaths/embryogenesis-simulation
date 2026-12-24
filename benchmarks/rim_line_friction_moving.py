"""Predeclared short moving panel after qualified static line friction."""
from fractions import Fraction
import argparse
import json
from pathlib import Path
import time
import traceback
import numpy as np

from benchmarks.rim_case_journal import DurableCase, _atomic_write
from benchmarks.rim_moving_balanced_cap import clean, sha
from benchmarks.rim_n64_clock import factors, frame_area, frame_energy
from benchmarks.rim_graded_subdivision import audit, quality
from benchmarks.rim_line_friction_static import OLD, REVIEW, SOURCES, values
from embryo.rim_line_friction import LineFrictionDoublet

ROOT=Path(__file__).resolve().parents[1]
STATIC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-static-v1')
STATIC_AUDIT=ROOT/'archive/study-reviews/2026-11-15-rim-line-friction/static-independent-audit.json'
OLD64=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-n64-separated-clock-v1')
OLD64_AUDIT=ROOT/'archive/study-reviews/2026-11-15-smooth-young/rim-n64-clock-final-independent-audit-20261115.json'
HORIZON=Fraction(1,128)
CAPS={16:(512,1024),32:(512,1024),64:(4096,8192)}


def frames(model,x):
    v=values(model,x)
    return {key:v[key] for key in ('gradient','volume_gradients','velocity','constrained_force',
        'area_weights','line_weights','metric_weights','multipliers','nodal_dissipation')}


def one(shape,n,den,out,pins):
    name=f'{shape}_n{n}_dt{den}';t0=time.monotonic()
    source=OLD/f'{shape}_n{n}_dt1024.npz'
    with DurableCase(out,name,metadata={'shape':shape,'n':n,'dt_den':den,'ell':.2,'pins':pins}) as journal:
        with np.load(source,allow_pickle=False) as z:
            x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];ii=z['interface_faces'].copy()
            targets=z['target_volumes'].copy();base=z['base_vertices'].copy();basevol=z['base_volumes'].copy()
        if not np.array_equal(x,base*factors(shape)):raise ValueError('source affine map mismatch')
        ratio=targets/basevol;det=float(np.prod(factors(shape)))
        model=LineFrictionDoublet(x,cells,ii,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,mobility=.05,
            target_volumes=targets,minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
        clock=Fraction(0);states=[x.copy()];clocks=[clock];force=[frames(model,x)];records=[];attempts=[];audits=[];issue=None;termination=None
        def arrays():return dict(state=states[-1],time=float(clocks[-1]),clock_numerator=str(clock.numerator),clock_denominator=str(clock.denominator),
          cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,base_vertices=base,base_volumes=basevol,**force[-1])
        def progress():return clean(dict(clock=str(clock),records=records,attempts=attempts,audits=audits,issue=issue,termination=termination,elapsed_seconds=time.monotonic()-t0))
        journal.checkpoint('initial_unaudited',arrays=arrays(),progress=progress());journal.mark('initial_frame_audit')
        audits.append(audit(x,cells,ii));disk_q=float(np.min(quality(x,ii)))
        if not audits[-1]['passed'] or disk_q<.5:issue='initial mesh gate failed';termination='gate_failure'
        journal.checkpoint('audited',arrays=arrays(),progress=progress())
        while not issue and clock<HORIZON:
            if len(records)>=256:issue='accepted step limit';termination='resource_limit';break
            if time.monotonic()-t0>=300:issue='wall limit at step boundary';termination='resource_limit';break
            request=min(Fraction(1,den),HORIZON-clock);req=float(request)
            if Fraction.from_float(req)>request:req=np.nextafter(req,0.)
            if req<=0:issue='nonadvancing clock';termination='solver_failure';break
            journal.mark('step')
            try:y,record=model.step(states[-1],req)
            except Exception as exc:
                attempts.extend(clean(getattr(exc,'attempts',[])));issue=type(exc).__name__+': '+str(exc);termination='solver_failure';break
            actual=Fraction.from_float(float(record['accepted_dt']))
            if not 0<actual<=request:issue='invalid accepted step';termination='solver_failure';break
            clock+=actual;attempts.extend(clean(record.pop('attempts')));records.append(clean(record));states.append(y.copy());clocks.append(clock);force.append(frames(model,y))
            journal.checkpoint('accepted_unaudited',arrays=arrays(),progress=progress());journal.mark('frame_audit')
            audits.append(audit(y,cells,ii))
            if not audits[-1]['passed']:issue='accepted frame failed mesh audit';termination='gate_failure'
            journal.checkpoint('audited',arrays=arrays(),progress=progress())
        E0=frame_energy(audits[0]);Ef=frame_energy(audits[-1]);A0=frame_area(audits[0]);Af=frame_area(audits[-1])
        gates=dict(completed=clock==HORIZON and not issue,embedded=all(a['passed'] for a in audits),disk_quality=disk_q>=.5,
          quality=all(r['minimum_triangle_quality']>=.15 for r in records),volume=all(r['maximum_volume_relative_error']<=1e-10 for r in records),
          energy=all(r['energy_change']<=1e-11 for r in records),accounting=all(r['energy_accounting_defect']<=r['energy_accounting_tolerance'] for r in records),
          finite=np.all(np.isfinite(states)) and all(all(np.all(np.isfinite(z)) for z in f.values()) for f in force),
          affine_volume=np.max(abs(ratio/det-1))<=1e-12)
        row=clean(dict(gates=gates,issue=issue,termination=termination,clock=str(clock),initial_disk_quality=disk_q,
          initial_energy=E0,final_energy=Ef,initial_area=A0,final_area=Af,energy_loss_fraction=(E0-Ef)/E0,area_change_fraction=(Af-A0)/A0,
          records=records,attempts=attempts,audits=audits,elapsed_seconds=time.monotonic()-t0))
        path=out/(name+'.npz')
        _atomic_write(path,lambda f:np.savez_compressed(f,states=np.asarray(states),times=np.asarray([float(c) for c in clocks]),
          clock_numerators=np.array([str(c.numerator) for c in clocks]),clock_denominators=np.array([str(c.denominator) for c in clocks]),
          cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,base_vertices=base,base_volumes=basevol,
          **{k:np.asarray([v[k] for v in force]) for k in force[0]}))
        row['states_sha']=sha(path)
        journal.finish(gates={k:bool(v) for k,v in gates.items()},progress={**progress(),'result':row})
        return row


def comparison(cases):
    effects={}; pairs={}; branch={}
    for n,caps in CAPS.items():
      for den in caps:
        c=cases.get(f'control_n{n}_dt{den}');s=cases.get(f'shape_n{n}_dt{den}')
        if c and s and all(c['gates'].values()) and all(s['gates'].values()):
            effects[f'{n}_{den}']=s['area_change_fraction']-c['area_change_fraction']
      for shape in ('control','shape'):
        a,b=(cases.get(f'{shape}_n{n}_dt{d}') for d in caps)
        if not a or not b:continue
        aa={r['accepted_dt'] for r in a['records']};bb={r['accepted_dt'] for r in b['records']}
        da=abs(a['area_change_fraction']-b['area_change_fraction']);de=abs(a['energy_loss_fraction']-b['energy_loss_fraction'])
        clock_passed=bool(all(a['gates'].values()) and all(b['gates'].values()) and aa=={1/caps[0]} and bb=={1/caps[1]} and not aa.intersection(bb))
        branch[f'time_{shape}_{n}']=dict(area_difference=da,energy_difference=de,accepted_coarse=sorted(aa),accepted_fine=sorted(bb),
           clock_passed=clock_passed,passed=bool(clock_passed and da<=1e-5 and de<=1e-6))
      if all(f'{n}_{d}' in effects for d in caps):
        a,b=(effects[f'{n}_{d}'] for d in caps);pairs[f'time_{n}']=effect_pair(a,b)
    for n1,n2 in ((16,32),(32,64)):
      for fine in (0,1):
        akey=f'{n1}_{CAPS[n1][fine]}';bkey=f'{n2}_{CAPS[n2][fine]}'
        if akey in effects and bkey in effects:pairs[f'mesh_{n1}_{n2}_{fine}']=effect_pair(effects[akey],effects[bkey])
        for shape in ('control','shape'):
          a=cases.get(f'{shape}_n{n1}_dt{CAPS[n1][fine]}');b=cases.get(f'{shape}_n{n2}_dt{CAPS[n2][fine]}')
          if a and b:
            da=abs(a['area_change_fraction']-b['area_change_fraction']);de=abs(a['energy_loss_fraction']-b['energy_loss_fraction'])
            branch[f'mesh_{shape}_{n1}_{n2}_{fine}']=dict(area_difference=da,energy_difference=de,passed=bool(all(a['gates'].values()) and all(b['gates'].values()) and da<=2e-4 and de<=1e-5))
    for name,pair in pairs.items():
        parts=name.split('_')
        meshes=[int(parts[1])] if parts[0]=='time' else [int(parts[1]),int(parts[2])]
        required=[f'time_{shape}_{n}' for n in meshes for shape in ('control','shape')]
        evaluable=all(key in branch for key in required)
        clock_passed=evaluable and all(branch[key]['clock_passed'] for key in required)
        pair['clock_evaluable']=bool(evaluable and clock_passed)
        pair['qualified_passed']=bool(pair['passed'] and clock_passed and all(branch[key]['passed'] for key in required))
    return dict(effects=effects,effect_pairs=pairs,branches=branch,
      complete=bool(len(effects)==6 and len(pairs)==7 and len(branch)==14),
      passed=bool(len(effects)==6 and len(pairs)==7 and len(branch)==14 and all(v['passed'] for v in pairs.values()) and all(v['passed'] for v in branch.values())))


def effect_pair(a,b):
    smaller=min(abs(a),abs(b));diff=abs(a-b)
    return dict(a=a,b=b,difference=diff,resolved=smaller>1e-6,same_sign=a*b>0,
       relative_to_smaller=diff/smaller if smaller else None,passed=bool(smaller>1e-6 and a*b>0 and diff<=.5*smaller))


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    static=json.loads((STATIC/'result.json').read_text());static_audit=json.loads(STATIC_AUDIT.read_text())
    if not static['static_passed'] or not static_audit['passed'] or static_audit['producer_sha256']!=sha(STATIC/'result.json'):
        raise ValueError('independent static gate not passed')
    previous=json.loads((OLD/'result.json').read_text());review=json.loads(REVIEW.read_text())
    previous64=json.loads((OLD64/'result.json').read_text());review64=json.loads(OLD64_AUDIT.read_text())
    if review['producer_sha256']!=sha(OLD/'result.json') or not all(review['checks'].values()) or review64['producer_sha256']!=sha(OLD64/'result.json') or not all(review64['checks'].values()):
        raise ValueError('upstream baseline audits not qualified')
    allinputs=[OLD/f'{s}_n{n}_dt{d}.npz' for n in (16,32) for s in ('control','shape') for d in CAPS[n]]
    allinputs += [OLD/f'{s}_n64_dt1024.npz' for s in ('control','shape')]
    allinputs += [OLD64/f'{s}_n64_dt{d}.npz' for s in ('control','shape') for d in CAPS[64]]
    paths=SOURCES+[Path(__file__).resolve(),ROOT/'tests/test_rim_line_friction_moving.py',STATIC/'result.json',STATIC_AUDIT,OLD64/'result.json',OLD64_AUDIT]+allinputs
    pins={str(p):sha(p) for p in paths};result=dict(scope='fixed-bond manufactured doublet; no chemistry or division',pins_before=pins,cases={},baseline_cases={},errors={})
    for n in (16,32,64):
      for shape in ('control','shape'):
        for den in CAPS[n]:
            name=f'{shape}_n{n}_dt{den}';old,rev,folder=(previous64,review64,OLD64) if n==64 else (previous,review,OLD)
            if sha(folder/(name+'.npz'))!=old['cases'][name]['states_sha'] or not rev['cases'][name]['passed' if n==64 else 'audit_passed']:
                raise ValueError('baseline audit failure '+name)
            with np.load(folder/(name+'.npz'),allow_pickle=False) as oldz, np.load(OLD/f'{shape}_n{n}_dt1024.npz',allow_pickle=False) as start:
                if any(not np.array_equal(oldz[k],start[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes')) or not np.array_equal(oldz['states'][0],start['states'][0]):
                    raise ValueError('baseline and intervention starting state mismatch '+name)
            result['baseline_cases'][name]=old['cases'][name]
    result['baseline_comparison']=comparison(result['baseline_cases'])
    for n in (64,32,16):
      for shape in ('control','shape'):
        for den in CAPS[n]:
            name=f'{shape}_n{n}_dt{den}'
            try:result['cases'][name]=one(shape,n,den,out,pins)
            except Exception as exc:result['errors'][name]=dict(type=type(exc).__name__,message=str(exc),traceback=traceback.format_exc())
            result['comparison']=comparison(result['cases'])
            tmp=out/'progress.tmp';tmp.write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');tmp.replace(out/'progress.json')
            print(name,'error' if name in result['errors'] else result['cases'][name]['gates'],flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=result['pins_after']==pins
    result['passed']=bool(result['pins_unchanged'] and not result['errors'] and len(result['cases'])==12 and result['comparison']['passed'])
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
