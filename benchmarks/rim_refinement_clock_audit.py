"""Independent saved-frame audit of the post-result two-mesh clock study."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_refinement_independent_audit import load, path_review, refinement_check, sha
from benchmarks.rim_strip_static_audit import values


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    result_path=args.root/'result.json'
    source=json.loads(result_path.read_text())
    pins=source['pins_before']
    checks={'pins_before_after_match':pins==source['pins_after'],
            'source_pins_current':all(sha(p)==h for p,h in pins.items())}
    out={'producer_result_sha256':sha(result_path),'audit_source_sha256':sha(__file__),
         'audit_helper_sha256':sha('benchmarks/rim_refinement_independent_audit.py'),
         'checks':checks,'cases':{}}
    coarse=load('archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/high_dt010_candidate.npz')
    refined=load('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-uniform-refinement-v1/refined.npz')
    checks['algebraic_planar_refinement']=refinement_check(coarse,refined)
    for label,base in [('coarse',coarse),('fine',refined)]:
        for den in (2048,4096):
            key=f'{label}_{den}'
            row,z=path_review(args.root/(key+'.npz'),source['paths'][key],base['vertices'],Fraction(1,den),Fraction(1,128))
            row['initial_topology_matches']=all(np.array_equal(z[n],base[n]) for n in ('cell_faces_0','cell_faces_1','interface_faces'))
            row['passed']=bool(row['passed'] and row['initial_topology_matches'])
            out['cases'][key]=row
            print('audit',key,'steps',row['accepted_steps'],'passed',row['passed'],flush=True)
    area0=out['cases']['coarse_2048']['areas'][0]
    energy0=values(coarse['vertices'],[coarse['cell_faces_0'],coarse['cell_faces_1']],coarse['interface_faces'])[2]
    comparisons={}
    for name,left,right,alimit,elimit in [
        ('within_coarse','coarse_2048','coarse_4096',.005,1e-5),
        ('within_fine','fine_2048','fine_4096',.005,1e-5),
        ('between_2048','coarse_2048','fine_2048',.05,1e-4),
        ('between_4096','coarse_4096','fine_4096',.05,1e-4)]:
        a,b=out['cases'][left],out['cases'][right]
        if not (a['passed'] and b['passed']):
            comparisons[name]={'evaluable':False}
            continue
        da=(a['areas'][-1]-b['areas'][-1])/area0
        de=(a['final_energy']-b['final_energy'])/energy0
        comparisons[name]=dict(evaluable=True,signed_contact_difference_over_initial=da,
            signed_energy_difference_over_initial=de,contact_agrees=bool(abs(da)<=alimit),
            energy_agrees=bool(abs(de)<=elimit))
    out['comparisons']=comparisons
    out['audit_integrity_passed']=bool(all(checks.values()) and all(c['passed'] for c in out['cases'].values()))
    with args.output.open('x') as f:
        json.dump(out,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'audit_integrity_passed':out['audit_integrity_passed'],'comparisons':comparisons}),flush=True)


if __name__=='__main__':
    main()
