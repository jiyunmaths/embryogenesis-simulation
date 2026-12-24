"""Reconstruct saved clocks, energy, volume, mesh quality and sampled collisions."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from benchmarks.rim_graded_subdivision import audit,sha
from benchmarks.rim_strip_static_audit import values
from embryo.vertex_mechanics_budgeted import VertexDoublet


def main():
    p=argparse.ArgumentParser(); p.add_argument('--root',required=True); p.add_argument('--output',required=True)
    args=p.parse_args(); root=Path(args.root); report_path=root/'result.json'; source=json.loads(report_path.read_text())
    if not source['pins_unchanged'] or any(sha(p)!=h for p,h in source['pins_before'].items()):
        raise ValueError('input pins do not verify')
    output={'result_sha256':sha(report_path),'source_sha256':sha(__file__),'cases':{}}
    for name,case in source['cases'].items():
        npz=root/(name+'.npz')
        if sha(npz)!=case['states_sha256']: raise ValueError('state hash mismatch')
        with np.load(npz,allow_pickle=False) as z:
            states=z['states'].copy(); cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()]; interface=z['interface_faces'].copy()
        records=case['records']
        if len(states)!=len(records)+1: raise ValueError('incomplete state records')
        vol0,q0,e0=values(states[0],cells,interface)
        model=VertexDoublet(states[0],cells,interface,gamma_medium=1.,gamma_contact=2.4,mobility=.05,
            target_volumes=vol0,minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
        results=[]; clock=Fraction(0); previous=(vol0,q0,e0)
        base=audit(states[0],cells,interface)
        for state,r in zip(states[1:],records):
            current=values(state,cells,interface); previous_state=states[len(results)]
            _,velocity=model.velocity(previous_state)
            dE=previous[2]-current[2]; expected=r['accepted_dt']*velocity['dissipation_rate']
            clock+=Fraction.from_float(r['accepted_dt'])
            shell=audit(state,cells,interface)
            checks={
                'clock':clock==Fraction(int(r['clock_numerator']),int(r['clock_denominator'])),
                'energy_before':abs(previous[2]-r['energy_before'])<1e-11,
                'energy_after':abs(current[2]-r['energy_after'])<1e-11,
                'quality':abs(current[1]-r['minimum_triangle_quality'])<1e-12 and current[1]>=.05,
                'volume':np.max(np.abs((current[0]-vol0)/vol0))<=1e-10,
                'dissipation_rate':abs(velocity['dissipation_rate']-r['dissipation_rate'])<1e-10,
                'dissipation_budget':abs(dE-expected)<=r['energy_accounting_tolerance']+1e-11,
                'energy_nonincreasing':dE>=-1e-11,'sampled_shell':shell['passed']}
            results.append({k:bool(v) for k,v in checks.items()}); previous=current
        fraction=Fraction(int(case['clock_numerator']),int(case['clock_denominator']))
        case_checks={'initial_shell':base['passed'],'steps':len(results)==case['steps'],
            'clock':clock==fraction,'all_step_checks':all(all(v.values()) for v in results),
            'complete_flag':bool(case['complete'])==(clock==Fraction(1,8) and case['issue'] is None)}
        if not records:
            case_checks['stopped_controls_reported']=bool(case['issue'] and case['rejected_attempts'])
        output['cases'][name]={'checks':{k:bool(v) for k,v in case_checks.items()},'step_count':len(results),
            'all_step_checks':results}
    output['passed']=all(all(c['checks'].values()) for c in output['cases'].values())
    with Path(args.output).open('x') as f: json.dump(output,f,indent=2,sort_keys=True); f.write('\n')
    print(json.dumps({k:v['checks'] for k,v in output['cases'].items()}))


if __name__=='__main__': main()
