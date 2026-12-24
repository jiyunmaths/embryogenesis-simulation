"""Bracket high-ligand exposure needed before returning to the 45.6% hold."""
import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from embryo.regulation import RegulatoryNetwork
from embryo.reporting import write_json
from . import zygote_partial_sham_terminal_dose as dose


hold = dose.hold
S = hold.S
OUTPUT = hold.OUTPUT.with_name('zygote-partial-sham-terminal-duration-v2')
PROTOCOL = S.B.REPO/'docs/zygote_partial_sham_terminal_duration_protocol.md'
GRID, UPPER = 100, 10_000


def pulse(initial, ligand, duration, chemistry, method, *, sample=False):
    if duration == 0.:
        return initial[None]

    def rhs(t, y):
        return S.marker_derivatives(y.reshape(initial.shape), 1., ligand, chemistry).ravel()

    points = np.linspace(0., duration, int(np.ceil(duration/.05))+1) if sample else [duration]
    solution = solve_ivp(rhs, (0., duration), initial.ravel(), method=method,
                         t_eval=points, max_step=hold.MAX_STEP, rtol=hold.RTOL, atol=hold.ATOL)
    if not solution.success or solution.y.shape[1]!=len(points):
        raise RuntimeError(f'High-ligand hold failed: {solution.message}')
    return solution.y.T.reshape(-1, *initial.shape)


def bracket(daughter, high_fraction, chemistry, method):
    post_ligand = daughter['ligand']
    high_ligand = post_ligand*(high_fraction/hold.FRACTION)
    initial = np.asarray(daughter['initial'])

    def passes(ticks):
        state = pulse(initial, high_ligand, ticks/GRID, chemistry, method)[-1]
        return dose.basin(state, post_ligand, chemistry, method)==-1

    lo, hi = 0, UPPER
    if passes(lo) or not passes(hi):
        raise ValueError('Duration search requires a failing and passing endpoint')
    while hi-lo>1:
        mid = (lo+hi)//2
        if passes(mid):
            hi = mid
        else:
            lo = mid
    return [lo, hi]


def confirm(daughters, duration, high_fraction, chemistry):
    addresses = sorted(daughters)
    initial = np.array([daughters[a]['initial'] for a in addresses]).T
    ligand = np.array([daughters[a]['ligand'] for a in addresses])
    equilibria = [hold.equilibrium_branches(f, chemistry) for f in ligand]
    classifier = RegulatoryNetwork(np.eye(len(ligand)), **{k:chemistry[k] for k in S.B.CHEM_KEYS})
    reports = {}
    for method in hold.METHODS:
        during = pulse(initial, ligand*(high_fraction/hold.FRACTION), duration,
                       chemistry, method, sample=True)
        labels = classifier.classify(during.reshape(len(during), -1), S.B.A.PRIMARY)
        after = hold.integrate(during[-1], ligand, chemistry, method)
        rows = hold.score(after, ligand, chemistry, equilibria)
        reports[method] = dict(
            settled_G=sum(row['terminal_label']==-1 for row in rows),
            terminal_not_G=[a for a,row in zip(addresses, rows, strict=True)
                            if row['terminal_label']!=-1],
            lost_G_during_hold=[a for a,trace in zip(addresses, labels.T, strict=True)
                                if np.any(trace!=-1)],
            lost_G_after_return=[a for a,row in zip(addresses, rows, strict=True)
                                 if row['first_exit'] is not None],
            latest_settled=max(row['t_settled']+duration for row in rows),
            state_at_return=dict(zip(addresses, during[-1].T, strict=True)),
            individual={a:dict(row, t_settled=row['t_settled']+duration,
                               first_exit=None if row['first_exit'] is None else row['first_exit']+duration)
                        for a,row in zip(addresses, rows, strict=True)})
    a, b = reports.values()
    for key in ('terminal_not_G', 'lost_G_during_hold', 'lost_G_after_return'):
        if a[key]!=b[key]:
            raise RuntimeError(f'Solver disagreement in 64-daughter confirmation for {key}')
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    files = [hold.OUTPUT/f'{case}_{variant}.json' for case in S.CASES
             for variant in hold.replay.VARIANTS]
    high_source = dose.OUTPUT/'comparison.json'
    chemistry_source = hold.OUTPUT/'registration.json'
    chemistry = S.B.read(chemistry_source)['chemistry']
    high_fraction = S.B.read(high_source)['fraction']
    if high_fraction != .51012:
        raise ValueError('The archived high-dose fraction changed')
    write_json(args.output/'registration.json', dict(
        grid=GRID, upper_ticks=UPPER, high_fraction=high_fraction, low_fraction=hold.FRACTION,
        protocol_sha256=S.B.sha(PROTOCOL), code_sha256=S.B.sha(Path(__file__)),
        hold_code_sha256=S.B.sha(Path(hold.__file__)), dose_code_sha256=S.B.sha(Path(dose.__file__)),
        inputs={str(path):S.B.sha(path) for path in [high_source, chemistry_source, *files]}))
    cohorts, brackets, minimums = {}, {}, {}
    for path in files:
        for source, daughters in S.B.read(path)['daughters'].items():
            key = f'{path.stem}_{source}'
            cohorts[key] = daughters
            targets = [a for a,row in daughters.items() if row['methods']['BDF']['terminal_label']==1]
            if len(daughters)!=64 or set(targets)!={'000111', '001110', '100011'}:
                raise ValueError('Unexpected baseline outcome')
            brackets[key] = {a:{m:bracket(daughters[a], high_fraction, chemistry, m)
                                for m in hold.METHODS} for a in sorted(targets)}
            if any(row['BDF']!=row['DOP853'] for row in brackets[key].values()):
                raise RuntimeError('Ligand duration bracket differs by solver')
            minimums[key] = max(row['BDF'][1] for row in brackets[key].values())
            print(key, brackets[key], flush=True)
    common = max(minimums.values())
    write_json(args.output/'brackets.json', dict(brackets=brackets, minimums=minimums, common=common))
    summary = {}
    for key, daughters in cohorts.items():
        local = minimums[key]
        summary[key] = {}
        for ticks in sorted({local-1, local, common-1, common}):
            result = confirm(daughters, ticks/GRID, high_fraction, chemistry)
            if any((r['settled_G']==64)!=(ticks>=local) for r in result.values()):
                raise RuntimeError(f'Full trajectory disagrees with basin bracket in {key}')
            write_json(args.output/f'{key}_{ticks}.json', result)
            summary[key][str(ticks)] = {m:{k:v for k,v in row.items()
                                          if k not in ('individual', 'state_at_return')}
                                        for m,row in result.items()}
    write_json(args.output/'comparison.json', dict(
        grid=GRID, common_minimum=common/GRID, local_minimums=minimums,
        duration_brackets=brackets, confirmations=summary))
    print('Verified common duration', common/GRID, flush=True)


if __name__=='__main__':
    main()
