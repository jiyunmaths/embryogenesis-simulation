"""Resume the native filling law after the qualified late cavity hold."""

import argparse
import json
from pathlib import Path
from unittest.mock import patch

from benchmarks import inner_expulsion_hold270 as hold270
from benchmarks import inner_expulsion_timing as timing
from benchmarks.inner_expulsion_timing_score import _position, _same_prefix


OUT = timing.layer.BENCH / 'inner-expulsion-resume270-v1'
PROTOCOL = timing.layer.ROOT / 'docs/inner_expulsion_resume270_protocol.md'
BRANCH_T, RELEASE_T = 28.125, 34.5
HOLD_DURATION = RELEASE_T - BRANCH_T
END = timing.END + HOLD_DURATION
SIMILARITY_PL = 10.


def hold_path(seed, dt):
    return hold270.OUT / f'{timing.pilot.run_name(seed, dt, "hold")}.json'


def input_hashes():
    paths = [Path(__file__), PROTOCOL, Path(__file__).with_name('inner_expulsion_resume270_score.py')]
    paths.extend(hold_path(seed, dt) for seed in timing.SEEDS for dt in timing.STEPS)
    return hold270.input_hashes() | {str(path.resolve()): timing.pilot.fingerprint(path) for path in paths}


class ResumeCavity(timing.TimingCavity):
    def __init__(self, params, chassis, arm, progress):
        if arm != 'resume':
            raise ValueError('The resume runner only accepts the resume arm')
        super().__init__(params, chassis, 'hold', progress)

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        if self.branch is not None and self.arm == 'hold' and t >= RELEASE_T:
            if round(t, 8) != RELEASE_T:
                raise ValueError(f'Native filling should restart exactly at t={RELEASE_T}')
            water = float(fluid[:, 0].sum() + self.body_water.sum())
            self.branch.update(release_t=round(t, 8), release_pl=water * self.water_pl)
            self.arm = 'full'
        return super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)


def compare(seed, dt, resume):
    from benchmarks.inner_expulsion_resume270_score import score

    hold = json.loads(hold_path(seed, dt).read_text())
    reference = hold270.compare(seed, dt, hold)
    result = dict(seed=seed, dt=dt, clean=resume['clean'], reached=resume['reached'],
                  error=resume.get('error'), hold_reference_qualified=reference.get('qualified', False))
    branch = resume['branch'] or {}
    if not reference.get('qualified') or branch.get('t') != BRANCH_T or branch.get('release_t') != RELEASE_T:
        return result

    full_rows = timing.archived_full(seed, dt)
    resume_rows = resume['history']
    prefix = _same_prefix(hold['history'], resume_rows, RELEASE_T)
    resumed = [row for row in resume_rows if row['t'] >= RELEASE_T]
    initial = _position(resumed[0])
    fixed_cohort = len(initial) == 64 and all(_position(row).keys() == initial.keys() for row in resumed)
    enclosed = all(row['share'] >= .8 and row['crossing'] == 0 and row['cavity'] for row in resumed)
    launch_water_error = abs(resumed[0]['water_pl'] - branch['release_pl'])
    native_start = next(row for row in full_rows if row['t'] == BRANCH_T)
    native_after = next(row for row in full_rows if row['t'] == BRANCH_T + 1.)
    resumed_after = next((row for row in resumed if row['t'] == RELEASE_T + 1.), None)
    native_rate = native_after['water_pl'] - native_start['water_pl']
    resumed_rate = None if resumed_after is None else resumed_after['water_pl'] - resumed[0]['water_pl']
    rate_ok = resumed_rate is not None and abs(resumed_rate - native_rate) <= .01 * abs(native_rate)
    result.update(branch=branch, hold_prefix_match=prefix, unchanged_64_cell_cohort=fixed_cohort,
                  enclosed_after_release=enclosed, launch_water_difference_pl=launch_water_error,
                  native_initial_rate_pl=native_rate, resumed_initial_rate_pl=resumed_rate, rate_match=rate_ok,
                  full_end_pl=full_rows[-1]['water_pl'], resumed_end_pl=resumed[-1]['water_pl'])
    result['qualified'] = bool(resume['clean'] and prefix and fixed_cohort and enclosed
                               and launch_water_error <= 1e-4 and rate_ok)
    if fixed_cohort:
        result['comparison'] = score(full_rows, resume_rows, reference['eligible'], BRANCH_T, RELEASE_T,
                                     persistence=hold270.PERSISTENCE, similarity_pl=SIMILARITY_PL)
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
                                             hold_pl=hold270.HOLD, branch_t=BRANCH_T, release_t=RELEASE_T,
                                             end=END, persistence=hold270.PERSISTENCE, similarity_pl=SIMILARITY_PL))
        return
    if json.loads(registration.read_text())['pins'] != input_hashes():
        raise RuntimeError('Registered inputs changed')
    if args.command == 'run':
        if args.seed is None or args.dt is None:
            parser.error('run needs --seed and --dt')
        # Keep the qualified timing runner fixed and specialize it for this invocation.
        with patch.multiple(timing, TimingCavity=ResumeCavity, BRANCH=hold270.HOLD, END=END):
            timing.run(args.seed, args.dt, 'resume', args.device, args.out)
        return
    results = []
    for seed in timing.SEEDS:
        for dt in timing.STEPS:
            file = args.out / f'{timing.pilot.run_name(seed, dt, "resume")}.json'
            if file.exists():
                results.append(compare(seed, dt, json.loads(file.read_text())))
    timing.pilot.write(args.out / 'summary.json', results)


if __name__ == '__main__':
    main()
