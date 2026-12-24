"""Short fixed-bond physical continuation after a static-only remesh screen."""
from fractions import Fraction
import argparse
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import ROOT, audit, sha
from embryo.vertex_mechanics_budgeted import VertexDoublet
from embryo.vertex_doublet import signed_volume_gradient

CASES=(('high_dt010',1/128),('high_dt020',1/64))


def plain(v):
    if isinstance(v,np.generic): return v.item()
    if isinstance(v,np.ndarray): return v.tolist()
    if isinstance(v,dict): return {k:plain(x) for k,x in v.items()}
    if isinstance(v,(tuple,list)): return [plain(x) for x in v]
    return v


def run_case(x,cells,interface,targets,dt,path):
    model=VertexDoublet(x,cells,interface,gamma_medium=1.,gamma_contact=2.4,mobility=.05,
        target_volumes=targets,minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
    initial_audit=audit(x,cells,interface)
    if not initial_audit['passed']: raise ValueError('initial collision or mesh audit failed')
    states=[x.copy()]; records=[]; clock=Fraction(0); horizon=Fraction(1,8); issue=None; rejected=[]
    geometry=model.geometry(x)
    audits=[initial_audit]; contact_areas=[geometry['interface_area']]
    while clock<horizon:
        if len(records)>=2048: issue='accepted step budget exhausted'; break
        request=min(Fraction.from_float(dt),horizon-clock)
        request_float=float(request)
        if Fraction.from_float(request_float)>request: request_float=np.nextafter(request_float,0.)
        try:
            candidate,record=model.step(states[-1],request_float)
        except Exception as error:
            issue=type(error).__name__+': '+str(error)
            rejected=plain(getattr(error,'attempts',[])); break
        increment=Fraction.from_float(float(record['accepted_dt']))
        if increment<=0 or increment>request: raise ValueError('invalid accepted clock step')
        clock+=increment
        assessment=audit(candidate,cells,interface)
        states.append(candidate.copy()); audits.append(assessment)
        geometry=model.geometry(candidate); contact_areas.append(geometry['interface_area'])
        rec=plain(record); rec['clock_numerator']=str(clock.numerator); rec['clock_denominator']=str(clock.denominator)
        records.append(rec)
        if not assessment['passed']: issue='accepted mesh audit failed'; break
        if record['accepted_dt']<1e-8: issue='accepted step below 1e-8'; break
    metrics=dict(complete=clock==horizon and issue is None,issue=issue,steps=len(records),
        clock_numerator=str(clock.numerator),clock_denominator=str(clock.denominator),
        clock=float(clock),rejected_attempts=rejected,initial_audit=initial_audit,
        accepted_audits=audits[1:],records=records,contact_areas=contact_areas)
    gates=dict(completed=metrics['complete'],embedded=all(a['passed'] for a in audits),
        quality=all(r['minimum_triangle_quality']>=.05 for r in records),
        volumes=all(r['maximum_volume_relative_error']<=1e-10 for r in records),
        energy=all(r['energy_change']<=1e-11 for r in records),
        dissipation=all(abs((r['energy_before']-r['energy_after'])-r['accepted_dt']*r['dissipation_rate'])
                        <=r['energy_accounting_tolerance'] for r in records))
    metrics['gates']={k:bool(v) for k,v in gates.items()}
    with path.open('xb') as f: np.savez_compressed(f,states=np.array(states),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=interface)
    metrics['states_sha256']=sha(path)
    return metrics


def main():
    p=argparse.ArgumentParser(); p.add_argument('--static-root',required=True); p.add_argument('--output',required=True)
    args=p.parse_args(); static=Path(args.static_root); out=Path(args.output); out.mkdir(parents=True,exist_ok=False)
    static_result=static/'result.json'; static_audit=static/'independent_static_audit.json'
    registration=json.loads(static_result.read_text()); independent=json.loads(static_audit.read_text())
    if not registration['all_passed'] or not independent['passed'] or sha(static_result)!=independent['static_report_sha256']:
        raise ValueError('registered static qualification missing')
    sources=[Path(__file__).resolve(),Path('docs/rim_strip_continuation_protocol.md').resolve(),
        Path('embryo/vertex_mechanics_budgeted.py').resolve(),Path('embryo/vertex_mechanics_fast.py').resolve(),
        Path('embryo/vertex_doublet.py').resolve(),Path('embryo/curved_contact_mesh_audit.py').resolve(),
        Path('embryo/vertex_intersection.py').resolve()]
    inputs=[static_result,static_audit,*(static/(name+'_candidate.npz') for name,_ in CASES),
            *(ROOT/(name+'.npz') for name,_ in CASES)]
    pins={str(path):sha(path) for path in sources+inputs}
    report=dict(scope='short fixed-bond mechanics only',pins_before=pins,cases={},
                static_instantaneous_energy_jumps={name:registration['cases'][name]['energy_jump'] for name,_ in CASES})
    for name,dt in CASES:
        with np.load(ROOT/(name+'.npz'),allow_pickle=False) as z:
            old=z['final_vertices'].copy(); oldcells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; interface=z['interface_faces'].copy()
        with np.load(static/(name+'_candidate.npz'),allow_pickle=False) as z:
            if not np.array_equal(old,z['original_vertices']) or not np.array_equal(interface,z['interface_faces']):
                raise ValueError('candidate mismatches parent')
            new=z['vertices'].copy(); newcells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]
        targets=np.array([signed_volume_gradient(old,f)[0] for f in oldcells])
        for label,x,cells in (('original',old,oldcells),('remesh',new,newcells)):
            key=name+'_'+label
            report['cases'][key]=run_case(x,cells,interface,targets,dt,out/(key+'.npz'))
            print(key,'complete',report['cases'][key]['complete'],'clock',report['cases'][key]['clock'],
                  'issue',report['cases'][key]['issue'],flush=True)
    report['pins_after']={p:sha(p) for p in pins}; report['pins_unchanged']=report['pins_after']==pins
    report['remeshed_passed']=report['pins_unchanged'] and all(all(report['cases'][name+'_remesh']['gates'].values()) for name,_ in CASES)
    with (out/'result.json').open('x') as f: json.dump(report,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')


if __name__=='__main__': main()
