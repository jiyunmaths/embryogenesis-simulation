"""Compare a held late cavity with continued filling in the same 64-cell histories."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

from benchmarks import inner_expulsion_timing as timing
from benchmarks.inner_expulsion_timing_score import _exposures, _position, _same_prefix


OUT = timing.layer.BENCH / 'inner-expulsion-hold270-v1'
PROTOCOL = timing.layer.ROOT / 'docs/inner_expulsion_hold270_protocol.md'
HOLD = 270.
HOLD_TOL = 1.
PERSISTENCE = 1.


def input_hashes():
    paths = (Path(__file__), PROTOCOL)
    return timing.input_hashes() | {str(path.resolve()): timing.pilot.fingerprint(path) for path in paths}


def retention(rows, cohort, branch_t):
    if not rows or rows[0]['t'] != branch_t:
        raise ValueError('The branch state is missing from the saved observations')
    initial = _position(rows[0])
    continuous = set(cohort)
    for row in rows:
        position = _position(row)
        if position.keys() != initial.keys():
            raise ValueError(f'The 64-cell cohort changed at t={row["t"]}')
        continuous.intersection_update(a for a in cohort if position[a])
    endpoint = rows[-1]
    final = _position(endpoint)
    events = _exposures(rows, cohort, PERSISTENCE)
    return dict(t=endpoint['t'], water_pl=endpoint['water_pl'], inside=sorted(a for a in cohort if final[a]),
                total_inside=sum(final.values()), continuous=sorted(continuous), events=events,
                later=sorted(a for a, event in events.items() if event['t'] >= branch_t + PERSISTENCE),
                last_scorable_t=endpoint['t'] - PERSISTENCE)


def compare(seed, dt, hold):
    result = dict(seed=seed, dt=dt, clean=hold['clean'], reached=hold['reached'], error=hold.get('error'))
    if not hold['branch'] or not hold['history']:
        return result

    full = timing.archived_full(seed, dt)
    anchor = next(row for row in full if len(row['addresses']) == 64)
    branch_t = hold['branch']['t']
    reference_branch = next(row for row in full if row['water_pl'] >= HOLD and row['share'] >= .8 and row['cavity'])
    if reference_branch['t'] != branch_t:
        raise ValueError('The native control and hold branch crossed 270 pL at different times')
    cohort = {a for a, inside in _position(anchor).items() if inside}
    inside_at_branch = {a for a, inside in _position(reference_branch).items() if inside}
    eligible = cohort & inside_at_branch
    through = min(hold['reached'], full[-1]['t'])
    after = {arm: [row for row in rows if branch_t <= row['t'] <= through]
             for arm, rows in {'fill': full, 'hold': hold['history']}.items()}
    start_pl = hold['branch']['water_pl']
    plateau = dict(start_pl=start_pl, max_drift_pl=max(abs(row['water_pl'] - start_pl) for row in after['hold']),
                   enclosed=all(row['share'] >= .8 and row['crossing'] == 0 and row['cavity']
                                for row in after['hold']))
    match = _same_prefix(full, hold['history'], branch_t)
    result.update(anchor_t=anchor['t'], branch_t=branch_t, duration=through - branch_t,
                  cohort=sorted(cohort), eligible=sorted(eligible),
                  prior_exposure=sorted(_exposures([row for row in full if anchor['t'] <= row['t'] <= branch_t],
                                                   eligible, PERSISTENCE)),
                  pre_match=match, plateau=plateau,
                  arms={arm: retention(rows, eligible, branch_t) for arm, rows in after.items()})
    result['qualified'] = bool(hold['clean'] and match and plateau['enclosed'] and plateau['max_drift_pl'] <= HOLD_TOL)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('register', 'run', 'score'))
    parser.add_argument('--seed', type=int, choices=timing.SEEDS)
    parser.add_argument('--dt', type=float, choices=timing.STEPS)
    parser.add_argument('--device', default='cuda:0')
    parser.add_argument('--out', type=Path, default=OUT)
    args = parser.parse_args()
    registration = args.out / 'registration.json'
    if args.command == 'register':
        args.out.mkdir(parents=True, exist_ok=False)
        timing.pilot.write(registration, dict(pins=input_hashes(), seeds=timing.SEEDS, steps=timing.STEPS,
                                             hold_pl=HOLD, end=timing.END, persistence=PERSISTENCE))
        return
    if json.loads(registration.read_text())['pins'] != input_hashes():
        raise RuntimeError('Registered inputs changed')
    if args.command == 'run':
        if args.seed is None or args.dt is None:
            parser.error('run needs --seed and --dt')
        # Reuse the qualified 50 pL runner with the trigger changed for this invocation.
        with patch.object(timing, 'BRANCH', HOLD):
            timing.run(args.seed, args.dt, 'hold', args.device, args.out)
        return
    results = []
    for seed in timing.SEEDS:
        for dt in timing.STEPS:
            path = args.out / f'{timing.pilot.run_name(seed, dt, "hold")}.json'
            if path.exists():
                results.append(compare(seed, dt, json.loads(path.read_text())))
    timing.pilot.write(args.out / 'summary.json', results)


if __name__ == '__main__':
    main()
