"""Repeat the fixed-bond midpoint panel with fixed-count volume retraction."""
import argparse
import json
from pathlib import Path
import numpy as np
import benchmarks.deformable_gap_midpoint as previous
from benchmarks.deformable_loaded_contact import ROOT, sha, write_json
from embryo.fixed_iteration_retraction import retract_two_updates

OLD = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
REPLAY = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fixed-iteration-retraction-replay-v1')


def run(output, audit_path):
    out=Path(output); audit_path=Path(audit_path)
    replay=json.loads((REPLAY/'result.json').read_text()); audit=json.loads(audit_path.read_text())
    # Independent audit schema checked here before opening the output directory.
    if not replay['passed'] or not audit.get('passed',False) or audit.get('errors') or audit.get('trials')!=3584 or len(audit.get('cases',{}))!=12:
        raise ValueError('independent saved-trial replay qualification is missing')
    if audit.get('replay_result_sha256') != sha(REPLAY/'result.json') or audit.get('source_result_sha256')!=sha(OLD/'result.json'):
        raise ValueError('independent replay audit is not pinned to the producer')
    auditor=audit_path.parent/'independent_audit.py'
    independent_geometry=ROOT/'archive/study-reviews/2026-11-16-deformable-shared-gap/static_audit.py'
    if audit.get('auditor_sha256')!=sha(auditor) or audit.get('independent_geometry_sha256')!=sha(independent_geometry):
        raise ValueError('independent audit source changed')
    for label,row in audit['cases'].items():
        if not row['passed'] or row['replay_sha256']!=sha(REPLAY/(label+'.npz')) or row['source_sha256']!=sha(OLD/(label+'.npz')):
            raise ValueError('independent case data changed')
    old=json.loads((OLD/'result.json').read_text())
    if not old['passed'] or old['pins_before']!=old['pins_after'] or any(sha(p)!=h for p,h in old['pins_before'].items()):
        raise ValueError('previous panel incomplete or its sources changed')
    if replay['pins_before']!=replay['pins_after'] or any(sha(p)!=h for p,h in replay['pins_before'].items()):
        raise ValueError('replay pins changed')
    sources=[Path(__file__).resolve(), ROOT/'docs/fixed_iteration_midpoint_protocol.md',
             ROOT/'embryo/fixed_iteration_retraction.py', REPLAY/'result.json', audit_path, auditor, independent_geometry, OLD/'result.json']
    sources += [REPLAY/(label+'.npz') for label in sorted(audit['cases'])]
    sources += [OLD/(label+'.npz') for label in sorted(old['cases'])]
    pins=dict(replay['pins_before']);pins.update({str(p):sha(p) for p in sources})
    for label,row in old['cases'].items():
        if sha(OLD/(label+'.npz'))!=row['sha256']:raise ValueError('old array mismatch')
    out.mkdir(parents=True,exist_ok=False)
    write_json(out/'registration.json',{'pins':pins,'meshes':[16,32],'clocks':previous.DENS,
                                       'load':[0,1],'horizon':previous.H})

    make_original=previous.make_model
    def make_candidate(n):
        model,x,cells,patch,target=make_original(n)
        base=model.model
        def retract(vertices):
            xx,info=retract_two_updates(base,vertices)
            d=xx-vertices
            return xx,{'newton_iterations':info['iterations'], 'newton_backtracks':0,
                       'correction_norm':float(np.linalg.norm(d)),
                       'maximum_vertex_correction':float(np.max(np.linalg.norm(d,axis=1)))}
        base.retract_volumes=retract
        return model,x,cells,patch,target
    previous.make_model=make_candidate
    cases={}; errors={}; comparisons={}
    for n in (16,32):
        for den in previous.DENS:
            for enabled in (False,True):
                label=f'load{int(enabled)}_n{n}_dt{den}'
                try:
                    cases[label]=previous.run_case(n,den,enabled,out)
                    if cases[label]['gates']['complete']:
                        with np.load(out/(label+'.npz')) as new,np.load(OLD/(label+'.npz')) as prior:
                            distance=float(np.max(abs(new['x'][-1]-prior['x'][-1])))
                            new_budget=new['energy']-new['energy'][0]-new['work']+new['dissipation']
                            old_budget=prior['energy']-prior['energy'][0]-prior['work']+prior['dissipation']
                            bd=float(np.max(abs(new_budget-old_budget)))
                            comparisons[label]={'endpoint_inf':distance,'budget_difference':bd,
                                                'passed':bool(distance<=1e-10 and bd<=1e-8)}
                except Exception as exc:errors[label]=f'{type(exc).__name__}: {exc}'
                write_json(out/'panel-progress.json',{'cases':cases,'errors':errors,'comparisons':comparisons})
    refinement={};controls={}
    for n in (16,32):
        for enabled in (False,True):
            labels=[f'load{int(enabled)}_n{n}_dt{den}' for den in previous.DENS]
            if not all(k in cases and cases[k]['gates']['complete'] for k in labels):continue
            arrays=[np.load(out/(k+'.npz')) for k in labels]
            e1=float(np.max(abs(arrays[0]['x'][-1]-arrays[1]['x'][-1])))
            e2=float(np.max(abs(arrays[1]['x'][-1]-arrays[2]['x'][-1])))
            ratio=e1/e2 if e2>1e-10 else None
            refinement[f'{n}_{int(enabled)}']={'e1':e1,'e2':e2,'ratio':ratio,
                 'passed':bool(e2<=1e-5 and (ratio>=2 if ratio is not None else e1<=2e-10))}
            for z in arrays:z.close()
        for den in previous.DENS:
            labels=[f'load{i}_n{n}_dt{den}' for i in (0,1)]
            if not all(k in cases and cases[k]['gates']['complete'] for k in labels):continue
            with np.load(out/(labels[0]+'.npz')) as a,np.load(out/(labels[1]+'.npz')) as b:
                rms=float(np.sqrt(np.mean(np.sum((a['x'][-1,a['rim']]-b['x'][-1,a['rim']])**2,axis=1))))
                matched=bool(np.array_equal(a['x'][0],b['x'][0]))
                controls[f'{n}_{den}']={'rms':rms,'matched':matched,'passed':bool(matched and rms>1e-7)}
    after={p:sha(p) for p in pins}
    result={'pins_before':pins,'pins_after':after,'cases':cases,'errors':errors,'comparisons':comparisons,
            'refinements':refinement,'controls':controls}
    result['passed']=bool(pins==after and not errors and len(cases)==12 and len(comparisons)==12 and
        len(refinement)==4 and len(controls)==6 and all(all(x['gates'].values()) for x in cases.values()) and
        all(x['passed'] for group in (comparisons,refinement,controls) for x in group.values()))
    write_json(out/'result.json',result)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);p.add_argument('--independent-audit',required=True)
    args=p.parse_args();run(args.output,args.independent_audit)
