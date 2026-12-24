"""Registered 2x2 cap shape/volume and resolution diagnostic."""
from fractions import Fraction
from pathlib import Path
import argparse
import json
import time
import traceback
import numpy as np

from benchmarks.rim_moving_balanced_cap import fixture, rim_metrics, sha, clean
from benchmarks.rim_graded_subdivision import audit, quality
from benchmarks.rim_case_journal import DurableCase, _atomic_write
from embryo.rim_force_balance import volume_gradient
from embryo.vertex_mechanics_budgeted import VertexDoublet
from embryo.curved_contact_mesh_audit import BROADPHASE_PATH

T=Fraction(1,128)
SHAPES=('control','shape','volume','combined')
NS=(16,32,64)
DENS=(512,1024)
SOURCE_PATHS=[Path(p) for p in (
 'docs/rim_cap_shape_volume_protocol.md','benchmarks/rim_moving_cap_decomposition.py',
 'benchmarks/rim_case_journal.py','benchmarks/rim_moving_balanced_cap.py',
 'benchmarks/rim_young_force_diagnostic.py','benchmarks/rim_graded_subdivision.py',
 'embryo/vertex_doublet.py','embryo/vertex_mechanics_fast.py',
 'embryo/vertex_mechanics_budgeted.py','embryo/rim_force_balance.py',
 'embryo/curved_contact_mesh_audit.py','embryo/vertex_intersection.py')]+[BROADPHASE_PATH]


def factors(shape):
    s=1.05; u=s**(1/3)
    return {'control':np.ones(3),'shape':np.array([1/u,1/u,s/u]),
            'volume':np.full(3,u),'combined':np.array([1.,1.,s])}[shape]


def frame_energy(a):
    return float(sum(a['free_areas'])+1.2*sum(a['interface_areas'].values()))


def frame_area(a):
    return float(sum(a['interface_areas'].values()))


def one(shape,n,den,out,pins):
    name=f'{shape}_n{n}_dt{den}'
    t0=time.monotonic()
    with DurableCase(out,name,metadata={'shape':shape,'n':n,'k':n//2,'dt_den':den,'pins':pins}) as journal:
        journal.mark('fixture')
        base,cells,ii=fixture(n,n//2)
        x=base*factors(shape)
        targets=np.array([volume_gradient(x,f)[0] for f in cells])
        baseline_volumes=np.array([volume_gradient(base,f)[0] for f in cells])
        ratio=targets/baseline_volumes
        determinant=float(np.prod(factors(shape)))
        model=VertexDoublet(x,cells,ii,gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=targets,
                            minimum_triangle_quality=.15,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
        clock=Fraction(0);states=[x.copy()];clocks=[0.];records=[];attempts=[];audits=[];issue=None;termination=None
        def arrays():return dict(states=np.asarray([states[-1]]),times=np.asarray([clocks[-1]]),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,base_vertices=base,base_volumes=baseline_volumes,factors=factors(shape))
        def progress():return clean(dict(clock=str(clock),records=records,attempts=attempts,audits=audits,issue=issue,termination=termination,elapsed_seconds=time.monotonic()-t0))
        journal.checkpoint('initial_unaudited',arrays=arrays(),progress=progress())
        journal.mark('initial_frame_audit')
        audits.append(audit(x,cells,ii))
        disk_q=float(np.min(quality(x,ii)))
        initial_rim=rim_metrics(x,cells)
        if not audits[-1]['passed'] or disk_q<.5:
            issue='initial mesh gate failed';termination='gate_failure'
        journal.checkpoint('audited',arrays=arrays(),progress=progress())
        while not issue and clock<T:
            if len(records)>=256:
                issue='accepted step limit';termination='resource_limit';break
            if time.monotonic()-t0>=120:
                issue='wall limit at step boundary';termination='resource_limit';break
            request=min(Fraction(1,den),T-clock);req=float(request)
            if Fraction.from_float(req)>request:req=np.nextafter(req,0.)
            if req<=0:
                issue='nonadvancing clock';termination='solver_failure';break
            journal.mark('step')
            try:y,record=model.step(states[-1],req)
            except Exception as e:
                attempts.extend(clean(getattr(e,'attempts',[])));issue=type(e).__name__+': '+str(e);termination='solver_failure'
                journal.checkpoint('audited',arrays=arrays(),progress=progress())
                journal.mark('step')
                raise
            actual=Fraction.from_float(float(record['accepted_dt']))
            if not 0<actual<=request:
                issue='invalid accepted step';termination='solver_failure';break
            clock+=actual
            attempts.extend(clean(record.pop('attempts')));records.append(clean(record));states.append(y.copy());clocks.append(float(clock))
            journal.checkpoint('accepted_unaudited',arrays=arrays(),progress=progress())
            journal.mark('frame_audit')
            frame=audit(y,cells,ii);audits.append(frame)
            if not frame['passed']:
                issue='accepted frame failed mesh audit';termination='gate_failure'
            journal.checkpoint('audited',arrays=arrays(),progress=progress())
        af=audits[-1];E0=frame_energy(audits[0]);Ef=frame_energy(af);A0=frame_area(audits[0]);Af=frame_area(af)
        gates=dict(completed=bool(clock==T and not issue),embedded=bool(all(a['passed'] for a in audits)),disk_quality=bool(disk_q>=.5),
                   quality=bool(all(r['minimum_triangle_quality']>=.15 for r in records)),
                   volume=bool(all(r['maximum_volume_relative_error']<=1e-10 for r in records)),
                   energy=bool(all(r['energy_change']<=1e-11 for r in records)),
                   accounting=bool(all(r['energy_accounting_defect']<=r['energy_accounting_tolerance'] for r in records)),
                   finite=bool(np.all(np.isfinite(states))),affine_volume=bool(np.all(np.abs(ratio/determinant-1)<=1e-12)))
        c=clean(dict(gates=gates,issue=issue,termination=termination,clock=str(clock),initial_disk_quality=disk_q,
             initial_quality=float(min(np.min(quality(x,f)) for f in cells)),initial_energy=E0,final_energy=Ef,
             initial_area=A0,final_area=Af,initial_volumes=targets,untransformed_volumes=baseline_volumes,
             affine_factors=factors(shape),volume_ratios=ratio,affine_determinant=determinant,
             energy_loss_fraction=(E0-Ef)/E0,area_change_fraction=(Af-A0)/A0,
             initial_rim=initial_rim,final_rim=rim_metrics(states[-1],cells),
             records=records,attempts=attempts,audits=audits,elapsed_seconds=time.monotonic()-t0))
        final_path=Path(out)/(name+'.npz')
        if final_path.exists():raise FileExistsError(str(final_path))
        _atomic_write(final_path,lambda f:np.savez_compressed(f,states=np.asarray(states),times=np.asarray(clocks),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=ii,target_volumes=targets,base_vertices=base,base_volumes=baseline_volumes,factors=factors(shape)))
        c['states_sha']=sha(final_path)
        journal.finish(gates=gates,progress={**progress(),'result':c})
        return c


def rel_pair(a,b):
    diff=abs(a-b); smaller=min(abs(a),abs(b)); resolved=smaller>1e-6
    return dict(a=a,b=b,absolute_difference=diff,smaller_magnitude=smaller,resolved=resolved,
                same_sign=bool(a*b>0),relative_to_smaller=(diff/smaller if smaller else None),
                passed=bool(resolved and a*b>0 and diff<=.5*smaller))


def comparisons(cases):
    effects={}; pair={};gates={}
    for n in NS:
        for d in DENS:
            keys=[f'{shape}_n{n}_dt{d}' for shape in SHAPES]
            if any(k not in cases or not all(cases[k].get('gates',{}).values()) for k in keys):continue
            z={shape:cases[f'{shape}_n{n}_dt{d}']['area_change_fraction'] for shape in SHAPES}
            effects[f'n{n}_dt{d}']={'shape':z['shape']-z['control'],'volume':z['volume']-z['control'],
               'combined':z['combined']-z['control'],'interaction':z['combined']-z['shape']-z['volume']+z['control']}
    for effect in ('shape','volume','combined','interaction'):
        for n in NS:
            k1,k2=(f'n{n}_dt{d}' for d in DENS)
            if k1 in effects and k2 in effects:pair[f'effect_time_{effect}_{n}']=rel_pair(effects[k1][effect],effects[k2][effect])
        for d in DENS:
            for a,b in ((16,32),(32,64)):
                k1,k2=f'n{a}_dt{d}',f'n{b}_dt{d}'
                if k1 in effects and k2 in effects:pair[f'effect_mesh_{effect}_{a}_{b}_{d}']=rel_pair(effects[k1][effect],effects[k2][effect])
            k1,k2=f'n16_dt{d}',f'n64_dt{d}'
            if k1 in effects and k2 in effects:pair[f'descriptive_effect_mesh_{effect}_16_64_{d}']=rel_pair(effects[k1][effect],effects[k2][effect])
    for shape in SHAPES:
        for n in NS:
            a,b=(cases.get(f'{shape}_n{n}_dt{d}') for d in DENS)
            if a and b and all(a['gates'].values()) and all(b['gates'].values()):
                de=abs(a['energy_loss_fraction']-b['energy_loss_fraction']);da=abs(a['area_change_fraction']-b['area_change_fraction'])
                gates[f'absolute_time_{shape}_{n}']=dict(energy_difference=de,area_difference=da,passed=bool(de<=1e-6 and da<=1e-5))
        for d in DENS:
            for n1,n2 in ((16,32),(32,64)):
                a,b=(cases.get(f'{shape}_n{n}_dt{d}') for n in (n1,n2))
                if a and b and all(a['gates'].values()) and all(b['gates'].values()):
                    de=abs(a['energy_loss_fraction']-b['energy_loss_fraction']);da=abs(a['area_change_fraction']-b['area_change_fraction'])
                    gates[f'absolute_mesh_{shape}_{n1}_{n2}_{d}']=dict(energy_difference=de,area_difference=da,passed=bool(de<=1e-5 and da<=2e-4))
    return dict(effects=effects,effect_pairs=pair,absolute_comparisons=gates)


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    pins={str(p):sha(p) for p in SOURCE_PATHS}
    result={'pins':pins,'cases':{},'errors':{},'comparisons':{},'planned_cases':len(SHAPES)*len(NS)*len(DENS)}
    # Highest resolution first supplies real early throughput and detects a resource bound.
    for n in reversed(NS):
        for shape in SHAPES:
            for d in DENS:
                name=f'{shape}_n{n}_dt{d}'
                try:result['cases'][name]=one(shape,n,d,out,pins)
                except Exception as e:
                    result['errors'][name]={'type':type(e).__name__,'message':str(e),'traceback':traceback.format_exc()}
                result['comparisons']=comparisons(result['cases'])
                tmp=out/'progress.tmp';tmp.write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');tmp.replace(out/'progress.json')
                print(name,'error' if name in result['errors'] else result['cases'][name]['gates'],
                      'seconds',result['cases'].get(name,{}).get('elapsed_seconds'),flush=True)
    result['pins_unchanged']=all(sha(p)==v for p,v in pins.items())
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
