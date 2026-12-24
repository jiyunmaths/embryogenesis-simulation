"""Separately registered timestep-only follow-up; never overwrites failed panel."""
from pathlib import Path
import argparse, json, traceback
import numpy as np
from benchmarks.rim_line_friction_nested_geometry import one, PREV, ROOT
from benchmarks.rim_line_friction_moving import clean, sha, effect_pair

PROTOCOL=ROOT/'docs/rim_line_friction_nested_clock_protocol.md'
PRIOR=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-nested-moving-v1')
STATIC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-line-friction-nested-static-v2')
AUDIT=ROOT/'archive/study-reviews/2026-11-15-rim-nested-geometry/moving-independent-audit.json'


def run(out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    prev=json.loads((PRIOR/'result.json').read_text());audit=json.loads(AUDIT.read_text())
    if not audit['passed'] or audit['producer_sha256']!=sha(PRIOR/'result.json'):raise ValueError('independent prior audit failed')
    inputs=[PROTOCOL,Path(__file__).resolve(),PRIOR/'result.json',AUDIT,STATIC/'static.json']+[PRIOR/f'{s}_nested_dt1024.npz' for s in ('control','shape')]
    inputs += [Path(p) for p in prev['pins_before']]
    pins={str(p):sha(p) for p in inputs}
    if any(pins.get(p)!=h for p,h in prev['pins_before'].items()):raise ValueError('prior scientific input/source pins changed')
    cases={};old=json.loads((PREV/'result.json').read_text())
    for shape in ('control','shape'):
        key=f'{shape}_nested_dt1024';c=prev['cases'][key]
        if not all(c['gates'].values()) or c['states_sha']!=sha(PRIOR/(key+'.npz')):raise ValueError('old fine path failed '+key)
        cases[key]=c
    result=dict(scope='one time-refinement of exact nested faceted doublet; no chemistry or division',pins_before=pins,reused_directory=str(PRIOR),cases=cases,errors={})
    for shape in ('control','shape'):
        key=f'{shape}_nested_dt2048'
        try:
            cases[key]=one(shape,2048,out,pins)
            with np.load(PRIOR/f'{shape}_nested_dt1024.npz',allow_pickle=False) as a, np.load(out/(key+'.npz'),allow_pickle=False) as b:
                cases[key]['matched_initial']=all(np.array_equal(a[k][0],b[k][0]) if k=='states' else np.array_equal(a[k],b[k]) for k in ('states','cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
        except Exception as e:result['errors'][key]=dict(type=type(e).__name__,message=str(e),traceback=traceback.format_exc())
        (out/'progress.json').write_text(json.dumps(clean(result),indent=2,allow_nan=False)+'\n');print(key, 'error' if key in result['errors'] else cases[key]['gates'],flush=True)
    result['pins_after']={p:sha(p) for p in pins};result['pins_unchanged']=pins==result['pins_after']
    comparison={}
    if len(cases)==4 and not result['errors'] and all(all(z['gates'].values()) for z in cases.values()) and all(cases[f'{s}_nested_dt2048']['matched_initial'] for s in ('control','shape')):
        nested={d:cases[f'shape_nested_dt{d}']['area_change_fraction']-cases[f'control_nested_dt{d}']['area_change_fraction'] for d in (1024,2048)}
        timebranch={s:dict(area=abs(cases[f'{s}_nested_dt1024']['area_change_fraction']-cases[f'{s}_nested_dt2048']['area_change_fraction']),energy=abs(cases[f'{s}_nested_dt1024']['energy_loss_fraction']-cases[f'{s}_nested_dt2048']['energy_loss_fraction'])) for s in ('control','shape')}
        coarse=old['cases']['shape_n16_dt1024']['area_change_fraction']-old['cases']['control_n16_dt1024']['area_change_fraction']
        other=old['cases']['shape_n32_dt1024']['area_change_fraction']-old['cases']['control_n32_dt1024']['area_change_fraction'];total=other-coarse;fine=nested[2048]
        numerical=bool(effect_pair(nested[1024],fine)['passed'] and all(q['area']<=1e-5 and q['energy']<=1e-6 for q in timebranch.values()) and min(abs(coarse),abs(other),abs(nested[1024]),abs(fine))>1e-6 and abs(total)>=1e-6)
        comparison=dict(coarse=coarse,nested=nested,independent32=other,time_effect=effect_pair(nested[1024],fine),time_branches=timebranch,total_difference=total,nested_minus_coarse=fine-coarse,independent_minus_nested=other-fine,nested_fraction=abs(fine-coarse)/abs(total) if total else None,independent_fraction=abs(other-fine)/abs(total) if total else None,passed=numerical)
    result['comparison']=comparison;result['passed']=bool(result['pins_unchanged'] and comparison.get('passed',False))
    with (out/'result.json').open('x') as f:json.dump(clean(result),f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);run(p.parse_args().output)
