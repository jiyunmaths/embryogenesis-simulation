"""Reconstruct directional retention and matched histories from the concentration arrays."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_ligand_withdrawal as run
from embryo.reporting import write_json


def marker(x):
    g, n = x[..., 0] / 2.202, x[..., 1] / 1.856
    return np.select([(g >= .8) & (n <= .1), (n >= .8) & (g <= .1),
                      (g >= .25) & (n >= .25)], ['G', 'N', 'C'], default='O')


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    review = Path(__file__).resolve().parent
    results = json.loads((review/'cells.json').read_text())
    parent = json.loads((run.source.REVIEW/'cells.json').read_text())
    lookup = {(r['history'], r['spread'], r['cell_id']): r for r in parent}
    observations = []
    max_rate = max_span = max_error = 0.
    for row in results:
        tag = (row['history'], row['spread'], row['cell_id'])
        prior = lookup.pop(tag)
        src, dest = run.source.OUT/prior['trace'], run.OUT/row['trace']
        assert sha(src) == row['parent_sha256'] == prior['sha256'] and sha(dest) == row['sha256']
        cell = run.source.parent.model.make_cell(row['gain'])
        bounds = cell.upper_bounds
        with np.load(src) as checkpoints, np.load(dest) as trajectories:
            assert int(checkpoints['focal']) == tag[0]*16 + tag[2] == row['focal']
            assert checkpoints['gain'] == prior['gain'] == row['gain']
            for arm in ('original', 'post_pulse'):
                idx = checkpoints['names'].tolist().index(arm)
                for condition in ('hold', 'intact', 'zero'):
                    start_markers, final_markers = [], []
                    for op in ('sham', 'G', 'N'):
                        key = f'{arm}_{op}_{condition}'
                        rec = row['cases'][key]
                        level = (0. if condition == 'zero' else float(checkpoints[
                            'ligand_' + (op if condition == 'hold' else 'sham')][-1]))
                        assert rec['ligand'] == level and rec['qualified']
                        x0 = checkpoints[op][-1, idx]
                        t = trajectories[key+'_time']
                        assert t[-1] in (2600., 3400.) and np.array_equal(
                            t, np.r_[np.arange(201)*.5, np.arange(105., t[-1]+1., 5.)])
                        b, r = (trajectories[key+'_'+m] for m in ('BDF', 'Radau'))
                        error = float(np.max(np.abs(b-r)/bounds))
                        max_error = max(error, max_error)
                        assert error <= 1e-6
                        for x in (b, r):
                            assert x.shape == (len(t), 4) and np.isfinite(x).all()
                            assert np.max(np.abs(x[0]-x0)/bounds) <= 1e-12
                            assert np.min(x/np.maximum(x0,bounds)) >= -1e-9
                            assert np.max(x/np.maximum(x0,bounds)) <= 1+1e-9
                            assert marker(x0).item() == rec['initial'] and marker(x[-1]).item() == rec['endpoint']
                            if condition == 'hold':
                                assert np.max(np.abs(x-x0)/bounds) <= 1e-6 and rec['endpoint'] == rec['initial']
                            for end in (t[-1]-200., t[-1]):
                                w = x[(t >= end-100.) & (t <= end)]
                                rate = float(np.max(np.abs([cell.rhs(v,level) for v in w])/bounds))
                                span = float(np.max(np.ptp(w,axis=0)/bounds))
                                assert max(rate,span) <= 1e-6 and np.all(marker(w) == marker(x[-1]))
                                max_rate, max_span = max(max_rate,rate), max(max_span,span)
                        start_markers.append(marker(x0).item())
                        final_markers.append(marker(b[-1]).item())
                    observations.append(dict(tag=tag, arm=arm, condition=condition,
                                             start=''.join(start_markers), final=''.join(final_markers)))
    assert not lookup and len(observations) == 138
    totals = {}
    for arm in ('original', 'post_pulse'):
        totals[arm] = {}
        for condition in ('hold', 'intact', 'zero'):
            subset = [x for x in observations if x['arm']==arm and x['condition']==condition]
            eligible = [x for x in subset if x['start'][1:] == 'GN']
            retained = [x for x in eligible if x['final'][1:] == 'GN']
            totals[arm][condition] = dict(
                transitions=dict(Counter(x['start']+' to '+x['final'] for x in subset)),
                both_eligible=len(eligible), eligible_histories=len({x['tag'][0] for x in eligible}),
                both_retained=len(retained), retained_histories=sorted({x['tag'][0] for x in retained}))
    write_json(review/'recount.json', dict(totals=totals, cells=observations, paths=len(observations)*3,
                                          max_rate=max_rate, max_span=max_span, max_path_error=max_error))
    print(json.dumps(totals, indent=2))


if __name__ == '__main__':
    main()
