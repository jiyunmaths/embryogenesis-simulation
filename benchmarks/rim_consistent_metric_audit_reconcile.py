"""Reconcile independently audited trajectory measurements and clock gates."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

from benchmarks.rim_consistent_metric_independent_audit import sha


def main():
    p = argparse.ArgumentParser(); p.add_argument('--root', type=Path, required=True)
    p.add_argument('--audits', type=Path, required=True); p.add_argument('--output', type=Path, required=True)
    a = p.parse_args(); raw = (a.root/'result.json').read_bytes(); report = json.loads(raw)
    caps = {16:(512,1024),32:(512,1024),64:(4096,8192)}
    names = [f'{s}_n{n}_dt{d}' for n, ds in caps.items() for s in ('control','shape') for d in ds]
    files = {name:a.audits/(name+'-independent-audit.json') for name in names}
    audits = {name:json.loads(path.read_text()) for name,path in files.items()}
    checks = dict(all_12_cases=set(names)==set(report['cases']),
      all_12_independently_reconstructed=all(v['reconstructed'] and v['completed'] for v in audits.values()),
      all_audit_files_match_case_arrays=all(v['case_sha256']==report['cases'][name]['states_sha']==sha(a.root/(name+'.npz')) for name,v in audits.items()),
      all_pins_current=report['pins_before']==report['pins_after'] and all(sha(p)==h for p,h in report['pins_before'].items()),
      no_unreported_producer_errors=not report['errors'])
    checkpoints = {}
    for name in names:
        journal = json.loads((a.root/(name+'.journal.json')).read_text())
        cp = journal['checkpoint']; case = report['cases'][name]
        with np.load(a.root/cp['file'], allow_pickle=False) as c, np.load(a.root/(name+'.npz'), allow_pickle=False) as t:
            passed = (cp['phase']=='audited' and sha(a.root/cp['file'])==cp['sha256'] and
              np.array_equal(c['state'],t['states'][-1]) and
              all(np.array_equal(c[k],t[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes','base_vertices','base_volumes')) and
              all(np.array_equal(c[k],t[k][-1]) for k in ('gradient','volume_gradients','velocity','constrained_force','metric_velocity','multipliers')) and
              str(c['clock_numerator'])==str(t['clock_numerators'][-1]) and str(c['clock_denominator'])==str(t['clock_denominators'][-1]) and
              float(c['time'])==float(t['times'][-1]) and str(t['clock_numerators'][0])=='0' and str(t['clock_denominators'][0])=='1' and float(t['times'][0])==0.)
        checkpoints[name] = bool(passed and journal['progress']['result']['states_sha']==case['states_sha'])
    checks['all_final_checkpoints_match_saved_trajectories'] = all(checkpoints.values())
    raw_effects={}; raw_effects_match=True
    for n, ds in caps.items():
        for den in ds:
            s=audits[f'shape_n{n}_dt{den}']; c=audits[f'control_n{n}_dt{den}']
            val=s['area_change_fraction']-c['area_change_fraction']; key=f'{n}_{den}'
            raw_effects[key]=val
            raw_effects_match &= abs(val-report['raw_completed_effects'][key])<=1e-12
    checks['raw_effects_reproduced'] = bool(raw_effects_match)
    branches={}
    for n, ds in caps.items():
        for shape in ('control','shape'):
            x,y=[audits[f'{shape}_n{n}_dt{d}'] for d in ds]
            ad=abs(x['area_change_fraction']-y['area_change_fraction'])
            ed=abs(x['energy_loss_fraction']-y['energy_loss_fraction'])
            clocks=x['accepted_dt_values']==[1/ds[0]] and y['accepted_dt_values']==[1/ds[1]]
            gates=all(x['recorded_gates'].values()) and all(y['recorded_gates'].values())
            key=f'time_{shape}_{n}'; expected=report['comparison']['branches'][key]
            passed=clocks and gates and ad<=1e-5 and ed<=1e-6
            branches[key]=dict(area_difference=ad,energy_difference=ed,clock_passed=clocks,passed=passed,
                agrees_with_producer=abs(ad-expected['area_difference'])<=1e-12 and abs(ed-expected['energy_difference'])<=1e-12
                    and clocks==expected['clock_passed'] and passed==expected['passed'])
    checks['all_branch_time_comparisons_reproduced']=all(v['agrees_with_producer'] for v in branches.values())
    pairs={}
    for n1,n2 in ((16,32),(32,64)):
        for index in (0,1):
            d1,d2=caps[n1][index],caps[n2][index]
            x,y=raw_effects[f'{n1}_{d1}'],raw_effects[f'{n2}_{d2}']; m=min(abs(x),abs(y))
            clock_ok=all(branches[f'time_{shape}_{n}']['passed'] for n in (n1,n2) for shape in ('control','shape'))
            raw_pass=m>1e-6 and x*y>0 and abs(x-y)<=.5*m
            pairs[f'{n1}_{n2}_{index}']=dict(first=x,second=y,relative_to_smaller=abs(x-y)/m if m else None,
                raw_screen_pass=bool(raw_pass),same_requested_cap=d1==d2,time_qualified=bool(clock_ok),
                qualified_effect_screen=bool(raw_pass and clock_ok))
    out=dict(producer_sha256=hashlib.sha256(raw).hexdigest(),auditor_sha256=sha(__file__),
        audit_sha256={name:sha(path) for name,path in files.items()},checks=checks,checkpoints=checkpoints,
        pass_all_audits=all(checks.values()),raw_effects=raw_effects,time_branches=branches,
        adjacent_mesh_pairs=pairs,producer_panel_passed=report['passed'])
    with a.output.open('x') as f: json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'checks':checks,'adjacent_mesh_pairs':pairs},indent=2),flush=True)
    raise SystemExit(0 if all(checks.values()) else 1)


if __name__ == '__main__': main()
