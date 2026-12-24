"""Reconcile independently audited finer-time paths without altering results."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from benchmarks.rim_graded_subdivision import quality


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--old', type=Path, required=True)
    p.add_argument('--reports', type=Path, nargs=4, required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    r = json.loads((a.root / 'result.json').read_text())
    old = json.loads((a.old / 'result.json').read_text())
    reports = {}
    checks = {
        'unchanged_pins': r['pins_before'] == r['pins_after'] and all(sha(path) == h for path, h in r['pins_before'].items()),
        'no_errors': not r['errors'],
    }
    for path in a.reports:
        z = json.loads(path.read_text())
        if not z['checks']['pins'] or not z['checks']['available_cases_audited'] or len(z['cases']) != 1:
            raise ValueError(f'bad frame report {path}')
        name, row = next(iter(z['cases'].items()))
        if name in reports:
            raise ValueError(f'duplicate report {name}')
        reports[name] = row
        if not row['passed'] or not row['complete']:
            raise ValueError(f'failed frame audit {name}')
    expected = {f'{s}_nested_dt{d}' for s in ('control', 'shape') for d in (2048, 4096)}
    checks['all_four_audited'] = set(reports) == expected
    branches = {}
    for shape in ('control', 'shape'):
        before, after = (f'{shape}_nested_dt{d}' for d in (2048, 4096))
        with np.load(a.old / (before + '.npz'), allow_pickle=False) as x, np.load(a.root / (after + '.npz'), allow_pickle=False) as y:
            same = bool(np.array_equal(x['states'][0], y['states'][0]) and all(np.array_equal(x[k], y[k]) for k in ('cell_faces_0', 'cell_faces_1', 'interface_faces', 'target_volumes')))
            q_old = min(float(np.min(quality(state, x['interface_faces']))) for state in x['states'])
            q_new = min(float(np.min(quality(state, y['interface_faces']))) for state in y['states'])
        o, n = reports[before], reports[after]
        clocks = o['accepted_dt_values'] == [1 / 2048] and n['accepted_dt_values'] == [1 / 4096] and o['clock'] == n['clock'] == '1/128'
        hashes = o['input_sha'] == sha(a.old / (before + '.npz')) == old['cases'][before]['states_sha'] and n['input_sha'] == sha(a.root / (after + '.npz')) == r['cases'][after]['states_sha']
        da = abs(o['area_change'] - n['area_change'])
        de = abs(o['energy_loss'] - n['energy_loss'])
        branches[shape] = dict(matched=same, clocks=clocks, hashes=hashes, old_quality_min=q_old, new_quality_min=q_new, area_difference=da, energy_difference=de, branch_gate=da <= 1e-5 and de <= 1e-6)
        checks['inputs_'+shape] = same and clocks and hashes and q_old >= .5 and q_new >= .5 and r['cases'][after]['matched_initial']
    effect_old = reports['shape_nested_dt2048']['area_change'] - reports['control_nested_dt2048']['area_change']
    effect_new = reports['shape_nested_dt4096']['area_change'] - reports['control_nested_dt4096']['area_change']
    smaller = min(abs(effect_old), abs(effect_new))
    effect_gate = smaller > 1e-6 and effect_old * effect_new > 0 and abs(effect_old-effect_new) <= .5*smaller
    c = r['comparison']
    spatial_floor = min(abs(c['coarse']), abs(c['independent32'])) > 1e-6 and abs(c['total_difference']) >= 1e-6
    science_gate = effect_gate and all(row['branch_gate'] for row in branches.values()) and spatial_floor
    checks['reproduced_outcome'] = bool(abs(c['nested']['2048']-effect_old) <= 1e-12 and abs(c['nested']['4096']-effect_new) <= 1e-12 and c['time_effect']['passed'] == effect_gate and c['passed'] == science_gate and r['passed'] == science_gate and all(abs(c['time_branches'][s]['area']-row['area_difference']) <= 1e-12 and abs(c['time_branches'][s]['energy']-row['energy_difference']) <= 1e-12 for s,row in branches.items()))
    out = dict(passed=bool(all(checks.values())), producer_sha256=sha(a.root/'result.json'), audit_sha256=sha(__file__), report_hashes={str(path):sha(path) for path in a.reports}, checks=checks, branches=branches, outcome=dict(effect_old=effect_old, effect_new=effect_new, relative_effect_change=abs(effect_old-effect_new)/smaller if smaller else None, effect_gate=effect_gate, science_gate=science_gate))
    with a.output.open('x') as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps(out, indent=2))


if __name__ == '__main__':
    main()
