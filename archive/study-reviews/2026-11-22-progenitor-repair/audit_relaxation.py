"""Check the full heterogeneous pre-depletion traces for the registered solver pairs."""
import argparse
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_repair as study
from embryo.reporting import write_json


def audit(run):
    reference = np.r_[np.tile(study.make_cell().upper_bounds, 16), 1.]
    records = []
    for spread in range(study.SPREADS):
        for pop in study.RADAU_POP_IDS:
            x, F = study.endpoint(spread, pop)
            initial = np.r_[x.ravel(), F, 0., 0.]
            cells = [study.make_cell(gain) for gain in study.gains(spread, pop)]
            pool = study.X.Pool(cells, study.ligand())
            traces = {}
            replays = {}
            for method in ('BDF', 'Radau'):
                times, state = study.X.integrate(pool, initial, 0., study.HET_RELAX, method)
                if not np.array_equal(times, np.arange(0, 601, 5)):
                    raise ValueError('unexpected pre-depletion observation times')
                traces[method] = state[:, :-2]
                path = run/'cases'/f'R-hetero-{spread}-{pop}-sham-0-{method}.npz'
                with np.load(path) as saved:
                    replays[method] = float(np.max(np.abs(state[-1, :-2]-saved['y_op'][:-2])/reference))
            discrepancy = float(np.max(np.abs(traces['BDF']-traces['Radau'])/reference))
            records.append({'spread': spread, 'history': pop, 'full_trace_discrepancy': discrepancy,
                            'saved_endpoint_discrepancy': replays})
    largest = max(r['full_trace_discrepancy'] for r in records)
    replay_error = max(v for r in records for v in r['saved_endpoint_discrepancy'].values())
    return {'pairs': records, 'samples_per_trace': 121, 'limit': 1.e-6,
            'max_normalized_path_difference': largest, 'max_saved_endpoint_discrepancy': replay_error,
            'passed': max(largest, replay_error) <= 1.e-6}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    args = parser.parse_args()
    write_json(Path(__file__).with_name('relaxation_audit.json'), audit(args.run))
