"""Independently reconcile matched-clock stored-frame audits and comparisons.

Frame reports are made with rim_line_friction_moving_independent_audit.py;
this script never imports the matched-clock producer or its comparison routine.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from benchmarks.rim_graded_subdivision import quality

ROOT = Path(__file__).resolve().parents[1]
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OLD = BASE / 'rim-line-friction-moving-v2'
NESTED = BASE / 'rim-line-friction-nested-finer-time-v1'
CLOCK = BASE / 'rim-line-friction-nested-clock-v1'
NESTED_AUDIT = ROOT / 'archive/study-reviews/2026-11-15-rim-nested-geometry/rim-nested-finer-time-independent-20261115.json'


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load(p):
    return json.loads(Path(p).read_text())


def pair(a, b):
    m = min(abs(a), abs(b))
    return bool(m > 1e-6 and a * b > 0 and abs(a-b) <= 0.5*m)


def run(folder, reports):
    result = load(folder / 'result.json')
    cases = result['cases']
    checks = {'source_pins': result['pins_before'] == result['pins_after'] and all(digest(p) == v for p, v in result['pins_before'].items()),
              'producer_complete': result['complete'] and not result['errors']}
    independent = {}
    file_hashes = {}
    prior = load(NESTED_AUDIT)
    if not prior['passed'] or prior['producer_sha256'] != digest(NESTED/'result.json'):
        raise ValueError('Prior nested audit unavailable or changed')
    for p, h in prior['report_hashes'].items():
        if digest(ROOT/p) != h:
            raise ValueError('Nested report changed: ' + p)
        reports.append(ROOT/p)
    for report in reports:
        content = load(report)
        if not content['checks']['pins'] or not content['checks']['available_cases_audited'] or len(content['cases']) != 1:
            raise ValueError('Invalid frame report: ' + str(report))
        name, row = next(iter(content['cases'].items()))
        if name in independent:
            raise ValueError('Duplicate case report: ' + name)
        if not row['passed'] or not row['complete']:
            raise ValueError('Failed frame audit: ' + name)
        independent[name] = row
        file_hashes[str(report)] = digest(report)
    expected = {f'{s}_{n}_dt{d}' for s in ('control','shape') for n in ('n16','nested','n32') for d in (2048,4096)}
    checks['all_expected_audited'] = set(independent) == expected
    summaries = {}
    for name in sorted(expected):
        row = independent[name]
        shape, n, dt = name.split('_')
        den = int(dt[2:])
        source = CLOCK if n == 'nested' and den == 2048 else NESTED if n == 'nested' else folder
        npz = source / (name + '.npz')
        reference = (CLOCK / (shape+'_nested_dt2048.npz')) if n == 'nested' else (OLD / (shape+'_'+n+'_dt1024.npz'))
        with np.load(npz, allow_pickle=False) as data, np.load(reference, allow_pickle=False) as ref:
            matched = np.array_equal(data['states'][0], ref['states'][0]) and all(np.array_equal(data[k], ref[k]) for k in ('cell_faces_0','cell_faces_1','interface_faces','target_volumes'))
            q = min(float(np.min(quality(x, data['interface_faces']))) for x in data['states'])
        hashes = digest(npz) == row['input_sha'] == cases[name]['states_sha']
        clocks = row['accepted_dt_values'] == [1/den] and row['clock'] == '1/128' and row['steps'] == den//128
        attempts = cases[name]['attempts']
        attempts_ok = len(attempts) == row['steps'] and all(a.get('accepted') and a.get('physical_step_accepted') and a.get('energy_accounting_checked') and a.get('dt') == 1/den and a.get('original_requested_dt') == 1/den and a.get('budget_halvings') == 0 for a in attempts)
        results_match = abs(row['area_change'] - cases[name]['area_change_fraction']) <= 1e-12 and abs(row['energy_loss']-cases[name]['energy_loss_fraction']) <= 1e-12
        checks['case_'+name] = bool(matched and q >= .5 and hashes and clocks and attempts_ok and results_match and all(cases[name]['gates'].values()))
        summaries[name] = dict(matched=bool(matched), interface_minimum=q, hashes=hashes, clocks=clocks, results_match=results_match,
                               attempts_ok=attempts_ok, area=row['area_change'], energy=row['energy_loss'], steps=row['steps'])
    E = {n:{d:summaries[f'shape_{n}_dt{d}']['area']-summaries[f'control_{n}_dt{d}']['area'] for d in (2048,4096)} for n in ('n16','nested','n32')}
    time = {}
    for n in E:
        branch = {}
        for s in ('control','shape'):
            a,b=(summaries[f'{s}_{n}_dt{d}'] for d in (2048,4096))
            da=abs(a['area']-b['area']); de=abs(a['energy']-b['energy'])
            branch[s]=dict(area=da,energy=de,passed=da<=1e-5 and de<=1e-6)
        time[n]=dict(branches=branch,effect=pair(E[n][2048],E[n][4096]),passed=pair(E[n][2048],E[n][4096]) and all(v['passed'] for v in branch.values()))
    dec = {}
    for d in (2048,4096):
        a,b,c=(E[n][d] for n in ('n16','nested','n32'))
        total=c-a; parts=[b-a,c-b]
        classes=[('above' if abs(v)>=.25*abs(total) else 'below') if abs(total)>1e-6 else 'unresolved' for v in parts]
        dec[d]=dict(total=total,parts=parts,classes=classes)
    threshold=.25*min(abs(dec[2048]['total']),abs(dec[4096]['total']))
    stability=[]
    for k in (0,1):
        a,b=dec[2048],dec[4096]; cls=a['classes'][k]
        agree=cls==b['classes'][k] and cls!='unresolved'
        sign=cls!='above' or a['parts'][k]*b['parts'][k]>0
        stability.append(agree and sign and abs(a['parts'][k]-b['parts'][k])<=threshold)
    decomposition_qualified=all(v['passed'] for v in time.values()) and all(abs(v['total'])>1e-6 for v in dec.values()) and all(stability)
    spatial={}
    for d in (2048,4096):
        branch={}
        for s in ('control','shape'):
            a,b=(summaries[f'{s}_{n}_dt{d}'] for n in ('n16','n32'))
            da=abs(a['area']-b['area']);de=abs(a['energy']-b['energy'])
            branch[s]=dict(area=da,energy=de,passed=da<=2e-4 and de<=1e-5)
        spatial[d]=dict(effect=pair(E['n16'][d],E['n32'][d]),branches=branch,
                        passed=all(v['passed'] for v in time.values()) and pair(E['n16'][d],E['n32'][d]) and all(v['passed'] for v in branch.values()))
    claimed=result['comparison']
    comparisons=True
    for n in E:
        comparisons &= claimed['time'][n]['passed']==time[n]['passed']
        for d in (2048,4096): comparisons &= abs(claimed['effects'][n][str(d)]-E[n][d])<=1e-12
    for d in (2048,4096):
        cd=claimed['decomposition'][str(d)]; own=dec[d]
        comparisons &= abs(cd['total']-own['total'])<=1e-12 and all(abs(x-y)<=1e-12 for x,y in zip(cd['parts'],own['parts'])) and cd['classifications']==own['classes']
        comparisons &= claimed['spatial_screen'][str(d)]['passed']==spatial[d]['passed']
    comparisons &= claimed['decomposition_qualified']==decomposition_qualified and [v['passed'] for v in claimed['components_stability']]==stability
    checks['comparison_reproduced']=bool(comparisons)
    return dict(passed=bool(all(checks.values())),checks=checks,producer_hash=digest(folder/'result.json'),audit_hash=digest(__file__),report_hashes=file_hashes,cases=summaries,effects=E,time=time,decomposition=dec,decomposition_qualified=decomposition_qualified,components_stable=stability,spatial=spatial)


if __name__ == '__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--reports',type=Path,nargs=8,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();data=run(a.root,a.reports)
    with a.output.open('x') as f: json.dump(data,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':data['passed'],'checks':data['checks'],'effects':data['effects'],'decomposition_qualified':data['decomposition_qualified'],'spatial':data['spatial']},indent=2))
