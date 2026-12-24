"""Reconstruct both pockets from flux accounting and locate every change of rank."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


def verify(directory):
    data = json.loads((directory/'results.json').read_text())
    if not data['audit']['passed']:
        raise ValueError('Numerical comparison did not qualify')
    changes = {}
    max_error = 0.
    for row in data['scenarios']:
        path = directory/row['trace']
        assert sha256(path.read_bytes()).hexdigest() == row['trace_sha256']
        with np.load(path) as trace:
            seconds = trace['seconds']
            np.testing.assert_array_equal(seconds, np.arange(3601))
            external = seconds * row['receiver']['supply_pL_min'] / 60
            a = row['donor_start_pL'] - trace['delivered_pL'] - trace['stored_pL']
            b = row['receiver']['volume_pL'] + external + trace['delivered_pL']
            err = max(np.max(abs(a-trace['donor_pL'])), np.max(abs(b-trace['neighbor_pL'])))
            assert err < 1e-6
            max_error = max(max_error, err)
            interval = np.array(data['times_min'][2:])
            ix = np.rint((interval-5)*60).astype(int)
            endpoint_rates = np.diff(np.column_stack((a[ix], b[ix])), axis=0)/np.diff(interval)[:,None]
            np.testing.assert_allclose(endpoint_rates, row['rates_pL_min'], rtol=0, atol=4e-7)
            d = b - a
            crossings = []
            for i in np.flatnonzero(np.diff((d>0).astype(int))):
                time = 5+(i-d[i]/(d[i+1]-d[i]))/60
                crossings.append(dict(minute=float(time), new_leader='B' if d[i+1]>0 else 'A'))
            if crossings and crossings[-1]['new_leader']=='B':
                assert abs(crossings[-1]['minute']-row['cross_min']) < 1e-5
            else:
                assert row['cross_min'] is None
            if row['threshold']=='1.8' and row['n']==192 and row['method']=='BDF':
                changes[row['trace']] = crossings
    output = dict(results_sha256=sha256((directory/'results.json').read_bytes()).hexdigest(),
                  tracks_verified=len(data['scenarios']), maximum_reconstruction_error_pL=float(max_error),
                  all_primary_rank_changes=changes)
    (directory/'verification.json').write_text(json.dumps(output,indent=2)+'\n')
    return output


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('directory',type=Path)
    args=parser.parse_args()
    result=verify(args.directory)
    print(result['tracks_verified'],'trajectories verified')
