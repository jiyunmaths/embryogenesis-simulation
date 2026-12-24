"""Scan pulse strength at fixed integrated exposure and confirm the minimum."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import repeat
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import bmat, eye

from embryo.reporting import write_json
from . import zygote_partial_sham_matched_exposure as matched


duration, hold, S = matched.duration, matched.hold, matched.S
OUTPUT = matched.OUTPUT.with_name('zygote-partial-sham-matched-threshold-v1')
PROTOCOL = S.B.REPO/'docs/zygote_partial_sham_matched_threshold_protocol.md'
GRID, LOW, HIGH = 100_000, 52_000, 55_000
TICKS = np.arange(LOW, HIGH+1)
TARGET = '100011'


def pulse_duration(ticks):
    return float(matched.EXPOSURE/(Fraction(int(ticks), GRID)-matched.BASELINE))


def flow(initial, ligand, time_scale, interval, chemistry, method):
    """Advance independent daughters in a batch, recording only final states."""
    def rhs(t, flat):
        return (time_scale*S.marker_derivatives(flat.reshape(2, -1), 1., ligand, chemistry)).ravel()

    options = {}
    if method=='BDF':
        diagonal = eye(initial.shape[1], format='csc')
        options['jac_sparsity'] = bmat([[diagonal, diagonal], [diagonal, diagonal]], format='csc')
    sol = solve_ivp(rhs, (0., interval), initial.ravel(), method=method,
                    t_eval=[interval], max_step=hold.MAX_STEP/np.max(time_scale),
                    rtol=hold.RTOL, atol=hold.ATOL, **options)
    if not sol.success or sol.y.shape[1]!=1 or not np.isfinite(sol.y).all() or sol.y.min()<=0.:
        raise RuntimeError(f'Invalid matched-exposure integration with {method}: {sol.message}')
    return sol.y[:, -1].reshape(initial.shape)


def scan(entry, chemistry):
    key, daughters = entry
    daughter = daughters[TARGET]
    low = daughter['ligand']
    high = low*TICKS/(GRID*hold.FRACTION)
    widths = np.array([pulse_duration(ticks) for ticks in TICKS])
    initial = np.repeat(np.asarray(daughter['initial'])[:, None], len(TICKS), axis=1)
    stable = [point for point in hold.equilibrium_branches(low, chemistry) if point['stable']]
    if [point['label'] for point in stable]!=[-1, 1]:
        raise ValueError('Expected a G-high and an N-high attractor')
    states = np.stack([point['state'] for point in stable])
    outcomes = {}
    for method in hold.METHODS:
        handoff = flow(initial, high, widths, 1., chemistry, method)
        end = flow(handoff, low, 1., hold.END-S.END, chemistry, method)
        distances = np.max(abs(end[None, :, :]-states[:, :, None]), axis=1)
        if (distances.min(axis=0).max()>hold.TOL or
                np.max(abs(S.marker_derivatives(end, 1., low, chemistry)))>hold.TOL):
            raise ValueError(f'Unsettled endpoint in {key} with {method}')
        outcomes[method] = np.argmin(distances, axis=0)==0
    a, b = outcomes.values()
    if not np.array_equal(a,b) or a[0] or not a[-1]:
        raise RuntimeError(f'The scan did not confirm both endpoints and solver agreement in {key}')
    print(key, 'first passing pulse percent', TICKS[np.flatnonzero(a)[0]]/(GRID/100), flush=True)
    return key, a


def confirm(entry, common, scans, chemistry, output):
    key, daughters = entry
    passes = scans[key]
    local = int(TICKS[np.flatnonzero(passes)[0]])
    summary = {}
    for ticks in sorted({local-1, local, common-1, common}):
        rows = duration.confirm(daughters, pulse_duration(ticks), ticks/GRID, chemistry)
        expected = [] if passes[ticks-LOW] else [TARGET]
        if any(row['terminal_not_G']!=expected for row in rows.values()):
            raise RuntimeError(f'The full cohort disagrees with the scan in {key} at {ticks}')
        write_json(output/f'{key}_{ticks}.json', rows)
        summary[str(ticks)] = {method:{k:v for k,v in row.items()
                                      if k not in ('individual','state_at_return')}
                               for method,row in rows.items()}
    return key, dict(minimum_ticks=local, confirmations=summary)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    files = [hold.OUTPUT/f'{case}_{variant}.json' for case in S.CASES
             for variant in hold.replay.VARIANTS]
    chemistry_file = hold.OUTPUT/'registration.json'
    reference = matched.OUTPUT/'registration.json'
    prior = S.B.read(reference)
    sources = {str(p):S.B.sha(p) for p in (chemistry_file, *files)}
    if any(prior['inputs'].get(p)!=digest for p,digest in sources.items()):
        raise ValueError('The saved t=36 states changed')
    chemistry = S.B.read(chemistry_file)['chemistry']
    cohorts = {f'{path.stem}_{source}':daughters for path in files
               for source,daughters in S.B.read(path)['daughters'].items()}
    write_json(args.output/'registration.json', dict(grid=GRID, interval=[LOW,HIGH],
        target=TARGET, excess_fraction_time=float(matched.EXPOSURE),
        protocol_sha256=S.B.sha(PROTOCOL),code_sha256=S.B.sha(Path(__file__)),
        inputs={**sources, str(reference):S.B.sha(reference)}))
    with ProcessPoolExecutor(max_workers=4) as pool:
        scans = dict(pool.map(scan, cohorts.items(), repeat(chemistry)))
        robust = np.logical_and.reduce(list(scans.values()))
        common = int(TICKS[np.flatnonzero(robust)[0]])
        write_json(args.output/'scan.json', dict(ticks=TICKS, passed=scans, passed_all=robust))
        summary = dict(pool.map(confirm, cohorts.items(), repeat(common),
                                repeat(scans), repeat(chemistry), repeat(args.output)))
    write_json(args.output/'comparison.json', dict(
        grid=GRID, common_minimum_ticks=common, width_at_minimum=pulse_duration(common),
        multiple_pass_intervals={k:bool(np.any(v[:-1]&~v[1:])) for k,v in scans.items()},
        variants=summary))
    print('Verified common minimum pulse percent',common/(GRID/100),flush=True)


if __name__=='__main__':
    main()
