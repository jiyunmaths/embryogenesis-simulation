"""Registered replay of volume projections on previously saved midpoint trials."""
import argparse
import json
import time
from pathlib import Path
import numpy as np
from benchmarks.deformable_gap_midpoint import make_model
from benchmarks.deformable_loaded_contact import ROOT, sha, write_json
from embryo.fixed_iteration_retraction import retract_two_updates

SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')


def run(output):
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    prior = json.loads((SOURCE/'result.json').read_text())
    if not prior['passed'] or len(prior['cases']) != 12:
        raise ValueError('original producer panel incomplete')
    if prior['pins_before'] != prior['pins_after'] or any(sha(p)!=h for p,h in prior['pins_before'].items()):
        raise ValueError('original producer source pins changed')
    sources = [Path(__file__).resolve(), ROOT/'docs/fixed_iteration_retraction_protocol.md',
               ROOT/'embryo/fixed_iteration_retraction.py', SOURCE/'result.json']
    sources += [SOURCE/(key+'.npz') for key in sorted(prior['cases'])]
    pins = dict(prior['pins_before']); pins.update({str(p): sha(p) for p in sources})
    for key, row in prior['cases'].items():
        if pins[str(SOURCE/(key+'.npz'))] != row['sha256']:
            raise ValueError('prior array hash mismatch: '+key)
    write_json(out/'registration.json', {'pins': pins, 'iterations': 2, 'volume_limit': 2e-13,
                                         'coordinate_limit': 1e-11, 'seconds_per_case': 300})
    results = {}
    for label in sorted(prior['cases']):
        clock = time.monotonic()
        n = int(label.split('_n')[1].split('_')[0]); model, *_ = make_model(n)
        err = None; positions=[]; trials=[]; refs=[]; updates=[]; residuals=[]
        try:
            with np.load(SOURCE/(label+'.npz'), allow_pickle=False) as z:
                h = np.diff(z['time'])
                for i, step in enumerate(h):
                    for trial, ref in ((z['x'][i]+.5*step*z['velocity'][i,:-1].reshape(z['x'][i].shape), z['mid_x'][i]),
                                       (z['x'][i]+step*z['mid_velocity'][i,:-1].reshape(z['x'][i].shape), z['x'][i+1])):
                        if time.monotonic()-clock > 300:
                            raise TimeoutError('case exceeded 300 seconds')
                        x, report = retract_two_updates(model.model, trial)
                        trials.append(trial); refs.append(ref); positions.append(x)
                        updates.append(report['update_norms']); residuals.append(report['volume_error'])
        except Exception as exc:
            err = f'{type(exc).__name__}: {exc}'
        data = {'trials':np.asarray(trials), 'old_positions':np.asarray(refs), 'positions':np.asarray(positions),
                'updates':np.asarray(updates), 'residuals':np.asarray(residuals)}
        with (out/(label+'.npz')).open('wb') as f:
            np.savez_compressed(f, **data)
        difference = float(np.max(np.abs(data['positions']-data['old_positions']))) if positions else None
        row = {'error':err, 'trials':len(positions), 'expected':2*prior['cases'][label]['steps'],
               'max_saved_difference':difference, 'max_relative_volume':float(np.max(residuals)) if residuals else None,
               'elapsed_seconds':time.monotonic()-clock, 'sha256':sha(out/(label+'.npz'))}
        row['passed'] = bool(err is None and row['trials']==row['expected'] and difference<=1e-11
                             and row['max_relative_volume']<=2e-13)
        results[label] = row
        write_json(out/'progress.json', results)
        print(label, json.dumps(row), flush=True)
    after = {p:sha(p) for p in pins}
    result = {'pins_before':pins, 'pins_after':after, 'cases':results}
    result['passed'] = bool(pins==after and len(results)==12 and all(r['passed'] for r in results.values()))
    write_json(out/'result.json',result)


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('--output',required=True)
    run(p.parse_args().output)
