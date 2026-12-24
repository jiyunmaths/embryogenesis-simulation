"""Secondary retrospective calibration using only the crossover interval water budget and A rate."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from replay import (Case, HERE, MECHANICS, PRIMARY, ReceivingPocket, TIMES, digest,
                    measurements, observed_rates, run, simulate, supply_rate)
from verify import verify


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    track = measurements()[PRIMARY]
    a0, b0 = track[2]
    target = observed_rates(track)[0,0]
    water = supply_rate(track,'event_budget')
    evaluations = []
    def objective(ratio):
        boundary = ReceivingPocket(b0, ratio*50/a0, water)
        trace = run((Case('peel'),96,'BDF'), inventory=a0, receiver=boundary)
        rate = (trace['donor_pL'][1500]-a0)/25
        evaluations.append(dict(ratio=ratio, donor_rate=float(rate)))
        return rate-target
    k = brentq(objective,.25,1.,xtol=.0001)
    jobs = [(args.directory,'peel',k,'event_budget',PRIMARY,n,m)
            for n,m in ((96,'BDF'),(192,'BDF'),(192,'Radau'))]
    with ProcessPoolExecutor(3) as pool:
        rows = list(pool.map(simulate,jobs))
    ref = rows[1]
    max_rate_change = max(float(np.abs(np.array(r['rates_pL_min'])-ref['rates_pL_min']).max()) for r in rows)
    errors = [abs(r['rates_pL_min'][0][0]-target) for r in rows]
    same_call = all((r['rates_in_band'],r['event_pass'],r['follow_pass'])
                    == (ref['rates_in_band'],ref['event_pass'],ref['follow_pass']) for r in rows)
    events = []
    leaders = []
    for r in rows:
        with np.load(args.directory/r['trace']) as trace:
            d = trace['neighbor_pL']-trace['donor_pL']
            indices = np.flatnonzero(np.diff((d>0).astype(int)))
            events.append([float(5+(i-d[i]/(d[i+1]-d[i]))/60) for i in indices])
            leaders.append([bool(d[i+1] > 0) for i in indices])
    same_order = all(v==leaders[0] for v in leaders)
    timing_change = float(np.ptp(events,axis=0).max()) if same_order and events[0] else None
    timing_ok = same_order and (timing_change is None or timing_change < .1)
    audit = dict(max_rate_refinement_pL_min=max_rate_change, max_fit_error_pL_min=max(errors),
                 events_min=events, max_rank_change_shift_min=timing_change,
                 passed=bool(max(errors)<.0002 and max_rate_change<.005 and same_call and timing_ok))
    receipt = dict(protocol_sha256=digest(HERE/'stiffness_fit.md'),
                   runner_sha256=digest(Path(__file__)), solver_sha256=digest(MECHANICS/'simulate.py'),
                   times_min=TIMES, fitted_ratio=k, target_A_rate=target, evaluations=evaluations,
                   scenarios=rows, audit=audit)
    (args.directory/'results.json').write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    if not audit['passed']:
        raise SystemExit(f'Failed numerical or calibration gate: {audit}')
    verify(args.directory)
    print(f'Fitted receiver stiffness ratio {k:.6f}. {len(evaluations)} calibration solves. Audit passed.')


if __name__=='__main__':
    main()
