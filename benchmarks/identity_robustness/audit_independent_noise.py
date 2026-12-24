"""Independent plain-loop recount of the registered paired stochastic study."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def band(pair, bounds):
    g, n = pair[0]/bounds[0], pair[1]/bounds[1]
    if n >= .8 and g <= .1:
        return 0
    if g >= .8 and n <= .1:
        return 1
    if g >= .25 and n >= .25:
        return 2
    return 3


def population_eligible(codes, kind):
    n = sum(c == 0 for c in codes)
    a = sum(c == 2 for c in codes)
    if kind == 'removal':
        return n >= 1 and a >= n and len(codes)-n >= 4
    return n >= 1 and a >= 1


def metrics(d, kind, eligible, time_index, bounds):
    paired, fractions, reverted, total_n = [], [], 0, 0
    code0 = d['prep_codes'][0]
    for pop in eligible:
        initial = code0[pop]
        bands = [[band(pair, bounds) for pair in row] for row in d['window_GN'][time_index, 0, :, pop]]
        if kind == 'removal':
            survivors = d['alive'][0,1,pop]
            new_n = sum(bool(survivors[j]) and initial[j] != 0 and bands[1][j] == 0 for j in range(16))
            untouched = sum(bool(survivors[j]) and initial[j] != 0 and bands[0][j] == 0 for j in range(16))
            paired.append(new_n-untouched)
        else:
            paired.append(sum(initial[j] != 1 and bands[1][j] == 1 for j in range(16))-
                          sum(initial[j] != 1 and bands[2][j] == 1 for j in range(16)))
            reverted += sum(initial[j] == 0 and bands[1][j] != 0 for j in range(16))
            total_n += sum(initial[j] == 0 for j in range(16))
        for b, states in enumerate(bands):
            alive = d['alive'][0,b,pop]
            living = [states[j] for j in range(len(states)) if alive[j]]
            fractions.append([sum(k == i for k in living)/len(living) for i in range(4)])
    arr = np.asarray(paired, dtype=float)
    return {'mean':float(arr.mean()), 'standard_error':float(arr.std(ddof=1)/np.sqrt(len(arr))) if len(arr)>1 else None,
            'differences':arr.astype(int).tolist(), 'band_fractions':np.asarray(fractions).reshape(len(eligible), len(bands), 4).mean(axis=0).tolist(),
            'original_N_reverted':int(reverted), 'original_N_total':int(total_n)}


def main(root):
    root = Path(root)
    receipt = json.loads((root/'execution_receipt.json').read_text())
    registration = json.loads((root/'registration.json').read_text())
    checks = {'registration_hash': sha(root/'registration.json') == receipt['registration_sha256'],
              'array_hashes': all(sha(root/name) == expected for name, expected in receipt['files'].items()),
              'source_hashes': all(sha(root/'source'/name) == expected for name, expected in receipt['source_sha256'].items())}
    arrays = {name:np.load(root/name, allow_pickle=False) for name in receipt['files']}
    bounds = [(registration['parameters']['vsg1']+registration['parameters']['vsg2'])/registration['parameters']['kdg'],
              (registration['parameters']['vsn1']+registration['parameters']['vsn2'])/registration['parameters']['kdn']]
    checks['finite'] = all(all(np.isfinite(v).all() for v in d.values()) for d in arrays.values())
    checks['identical_preparations'] = all(np.array_equal(arrays['removal_'+step+'.npz']['prep_state'], arrays['addition_'+step+'.npz']['prep_state']) for step in ('fine','coarse'))
    for step in ('fine','coarse'):
        r, a = arrays['removal_'+step+'.npz'], arrays['addition_'+step+'.npz']
        reconstructed = np.asarray([[band(pair, bounds) for pair in population] for population in r['prep_window'][0]])
        checks['preparation_bands_'+step] = bool(np.array_equal(reconstructed,r['prep_codes'][0]) and np.array_equal(reconstructed,a['prep_codes'][0]))
    result = {'checks':checks, 'registration_sha256':receipt['registration_sha256'],
              'audit_source_sha256':sha(Path(__file__).resolve()), 'assays':{}}
    for kind in ('removal','addition'):
        fine, coarse = arrays[kind+'_fine.npz'], arrays[kind+'_coarse.npz']
        fset = {i for i, v in enumerate(fine['prep_codes'][0]) if population_eligible(v, kind)}
        cset = {i for i, v in enumerate(coarse['prep_codes'][0]) if population_eligible(v, kind)}
        eligible = sorted(fset & cset)
        report = {'eligible_fine':sorted(fset),'eligible_coarse':sorted(cset),'common_eligible':eligible,
                  'eligibility_disagreements':sorted(fset^cset), 'per_time':{}}
        checks[kind+'_enough'] = len(eligible)>=16
        checks[kind+'_eligibility'] = len(fset^cset)<=2
        if len(eligible) < 16:
            result['assays'][kind] = report
            continue
        for ti, t in enumerate(registration['readout_times']):
            f, c = metrics(fine, kind, eligible, ti, bounds), metrics(coarse, kind, eligible, ti, bounds)
            report['per_time'][str(t)] = {'fine':f,'coarse':c}
        f = report['per_time']['300.0']['fine']; c = report['per_time']['300.0']['coarse']
        report['primary_supported'] = bool(f['mean'] > 2*f['standard_error'] and c['mean'] > 2*c['standard_error'])
        report['primary_effect_step_gap'] = abs(f['mean']-c['mean'])
        checks[kind+'_paired_effect'] = report['primary_effect_step_gap']<=.25
        report['max_fraction_step_gap'] = max(np.abs(np.asarray(v['fine']['band_fractions'])-np.asarray(v['coarse']['band_fractions'])).max() for v in report['per_time'].values())
        report['max_fraction_step_gap'] = float(report['max_fraction_step_gap'])
        checks[kind+'_fractions'] = report['max_fraction_step_gap']<=.03
        result['assays'][kind] = report
    result['all_gates_pass'] = all(checks.values())
    (root/'independent_recount.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main(sys.argv[1])
