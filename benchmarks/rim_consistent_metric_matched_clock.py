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
from embryo.rim_consistent_metric import ConsistentMetricDoublet

ROOT=Path(__file__).resolve().parents[1]
STATIC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-static-v1')
STATIC_AUDIT=ROOT/'archive/study-reviews/2026-11-15-rim-line-friction/static-independent-audit.json'
OLD64=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-n64-separated-clock-v1')
OLD64_AUDIT=ROOT/'archive/study-reviews/2026-11-15-smooth-young/rim-n64-clock-final-independent-audit-20261115.json'
HORIZON=Fraction(1,128)
CAPS={16:(512,1024),32:(512,1024),64:(4096,8192)}
CAPS={n:(8192,16384) for n in (16,32,64)}
PROTOCOL=ROOT/'docs/rim_consistent_metric_matched_clock_protocol.md'
PREVIOUS=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-consistent-metric-moving-v1')
PREVIOUS_AUDIT=ROOT/'archive/study-reviews/2026-11-15-rim-consistent-metric/panel-independent-reconciliation-v2.json'
PREVIOUS_AUDIT_DIR=PREVIOUS_AUDIT.parent


def frames(model,x):
    energy,g=model.energy_gradient(x); _,vg=model.volumes_and_gradients(x)
    velocity,info=model.velocity(x); matrix=model.metric_matrix(x)
    residual=g-np.einsum('k,kij->ij',info['multipliers'],vg)
    return dict(gradient=g,volume_gradients=vg,velocity=velocity,constrained_force=-residual,
      metric_velocity=matrix@velocity,multipliers=info['multipliers'])


def one(shape,n,den,out,pins):
    name=f'{shape}_n{n}_dt{den}';t0=time.monotonic()
    source=OLD/f'{shape}_n{n}_dt1024.npz'
    with DurableCase(out,name,metadata={'shape':shape,'n':n,'dt_den':den,'ell':.2,'pins':pins}) as journal:
        with np.load(source,allow_pickle=False) as z:
            x=z['states'][0].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];ii=z['interface_faces'].copy()
            targets=z['target_volumes'].copy();base=z['base_vertices'].copy();basevol=z['base_volumes'].copy()
        if not np.array_equal(x,base*factors(shape)):raise ValueError('source affine map mismatch')
        ratio=targets/basevol;det=float(np.prod(factors(shape)))
        model=ConsistentMetricDoublet(x,cells,ii,friction_length=.2,gamma_medium=1.,gamma_contact=1.2,mobility=.05,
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
        gates=dict(completed=clock==HORIZON and not issue,embedded=all(a['passed'] for a in audits),disk_quality=all(float(np.min(quality(v,ii)))>=.5 for v in states),clock_all=bool(records) and all(r['accepted_dt']==1/den for r in records),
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


def run(out,static_dir,audit_file):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    static_dir=Path(static_dir); audit_file=Path(audit_file)
    static=json.loads((static_dir/'result.json').read_text()); audit_result=json.loads(audit_file.read_text())
    if not static['static_passed'] or not audit_result['passed'] or audit_result['producer_sha256']!=sha(static_dir/'result.json'):
        raise ValueError('independent static qualification required')
    for path,h in static['pins_after'].items():
        if sha(path)!=h:raise ValueError('static input hash changed: '+path)
    for key,v in static['cases'].items():
        if sha(static_dir/(key+'.npz'))!=v['arrays_sha']:raise ValueError('static data changed: '+key)
    old=json.loads((PREVIOUS/'result.json').read_text())
    old_audit=json.loads(PREVIOUS_AUDIT.read_text())
    if not old_audit['pass_all_audits'] or old_audit['producer_sha256']!=sha(PREVIOUS/'result.json'):
        raise ValueError('previous panel independent reconstruction required for reuse')
    if old['pins_before']!=old['pins_after'] or any(sha(p)!=h for p,h in old['pins_before'].items()):
        raise ValueError('previous panel provenance changed')
    paths=[Path(__file__).resolve(),PROTOCOL,PREVIOUS/'result.json',PREVIOUS_AUDIT,static_dir/'result.json',audit_file]+[static_dir/(key+'.npz') for key in static['cases']]
    for shape in ('control','shape'):
        name=f'{shape}_n64_dt8192'
        prior=old['cases'][name]; report_path=PREVIOUS_AUDIT_DIR/(name+'-independent-audit.json')
        check=json.loads(report_path.read_text()); data_path=PREVIOUS/(name+'.npz')
        if (sha(report_path)!=old_audit['audit_sha256'][name] or sha(data_path)!=prior['states_sha']
            or sha(data_path)!=check['case_sha256'] or not check['reconstructed'] or not check['completed']
            or not all(prior['gates'].values()) or not all(check['recorded_gates'].values())
            or check['accepted_dt_values']!=[1/8192]):
            raise ValueError('prior case not qualified for exact reuse: '+name)
        paths.extend([report_path,data_path,PREVIOUS/(name+'.journal.json')])
    paths += [ROOT/p for p in ('benchmarks/rim_case_journal.py','benchmarks/rim_n64_clock.py',
      'benchmarks/rim_graded_subdivision.py','benchmarks/rim_moving_balanced_cap.py',
      'benchmarks/rim_line_friction_static.py','embryo/rim_force_balance.py',
      'embryo/curved_contact_mesh_audit.py','embryo/vertex_intersection.py')]
    from embryo.curved_contact_mesh_audit import BROADPHASE_PATH
    paths.append(BROADPHASE_PATH)
    paths.extend(Path(p) for p in static['pins_after'])
    pins={str(p):sha(p) for p in paths};result=dict(scope='consistent P1 fixed-contact manufactured doublet; no biology',pins_before=pins,cases={},errors={},case_sources={})
    for n in (64,32,16):
      for shape in ('control','shape'):
        for den in CAPS[n]:
            name=f'{shape}_n{n}_dt{den}'
            try:
                if n==64 and den==8192:
                    result['cases'][name]=old['cases'][name]
                    result['case_sources'][name]=str(PREVIOUS)
                else:
                    result['cases'][name]=one(shape,n,den,out,pins)
                    result['case_sources'][name]=str(out.resolve())
            except Exception as exc:result['errors'][name]=dict(type=type(exc).__name__,message=str(exc),traceback=traceback.format_exc())
            result['comparison']=comparison(result['cases'])
            result['raw_completed_effects']={}
            for nn,ds in CAPS.items():
              for dd in ds:
                cc=result['cases'].get(f'control_n{nn}_dt{dd}');ss=result['cases'].get(f'shape_n{nn}_dt{dd}')
                if cc and ss and cc['gates']['completed'] and ss['gates']['completed']:
                    result['raw_completed_effects'][f'{nn}_{dd}']=ss['area_change_fraction']-cc['area_change_fraction']
            tmp=out/'progress.tmp';tmp.write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');tmp.replace(out/'progress.json')
            print(name,'error' if name in result['errors'] else result['cases'][name]['gates'],flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=result['pins_after']==pins
    result['passed']=bool(result['pins_unchanged'] and not result['errors'] and len(result['cases'])==12 and result['comparison']['passed'])
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--static-dir',required=True);p.add_argument('--static-audit',required=True)
    a=p.parse_args();run(a.output,a.static_dir,a.static_audit)
