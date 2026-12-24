"""Find the smallest held ligand grid point that settles all daughters G-high."""
import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from embryo.reporting import write_json
from . import zygote_partial_sham_terminal_hold as hold


S = hold.S
OUTPUT = hold.OUTPUT.with_name('zygote-partial-sham-terminal-dose-v1')
PROTOCOL = S.B.REPO/'docs/zygote_partial_sham_terminal_dose_protocol.md'
GRID = 100_000
LOW, HIGH = 45_600, 60_000
ORDER_MARGIN = 1e-7


def basin(initial, ligand, chemistry, method):
    branches = hold.equilibrium_branches(ligand, chemistry)
    if [point['stable'] for point in branches] != [True, False, True]:
        raise ValueError('Expected two attractors and an intervening saddle')
    saddle = branches[1]['state']

    def rhs(t, y):
        return S.marker_derivatives(y, 1., ligand, chemistry)

    def g_side(t, y):
        return min(saddle[0]-y[0], y[1]-saddle[1])-ORDER_MARGIN

    def n_side(t, y):
        return min(y[0]-saddle[0], saddle[1]-y[1])-ORDER_MARGIN

    events = (g_side, n_side)
    for label, event in zip((-1, 1), events, strict=True):
        if event(S.END, initial)>=0.:
            return label
        event.terminal = True
        event.direction = 1
    sol = solve_ivp(rhs, (S.END, hold.END), initial, method=method, events=events,
                    max_step=hold.MAX_STEP, rtol=hold.RTOL, atol=hold.ATOL)
    if sol.status != 1:
        raise RuntimeError(f'Unresolved basin at ligand {ligand:.10f} using {method}')
    return -1 if len(sol.t_events[0]) else 1


def bracket(initial, sham, chemistry, method):
    lo, hi = LOW, HIGH
    if basin(initial, sham*(lo/GRID), chemistry, method)!=1:
        raise ValueError('Expected an N-high outcome at the lower bracket')
    if basin(initial, sham*(hi/GRID), chemistry, method)!=-1:
        raise ValueError('Expected a G-high outcome at the upper bracket')
    while hi-lo>1:
        midpoint = (lo+hi)//2
        if basin(initial, sham*(midpoint/GRID), chemistry, method)==-1:
            hi = midpoint
        else:
            lo = midpoint
    return [lo, hi]


def confirmation(daughters, ticks, chemistry):
    addresses = sorted(daughters)
    initial = np.array([daughters[a]['initial'] for a in addresses]).T
    sham = np.array([daughters[a]['ligand'] for a in addresses])/hold.FRACTION
    ligand = (ticks/GRID)*sham
    equilibria = [hold.equilibrium_branches(value, chemistry) for value in ligand]
    outputs = {}
    for method in hold.METHODS:
        path = hold.integrate(initial, ligand, chemistry, method)
        outcomes = hold.score(path, ligand, chemistry, equilibria)
        outputs[method] = dict(
            settled_g=sum(row['terminal_label']==-1 for row in outcomes),
            lost_g=[a for a,row in zip(addresses, outcomes, strict=True) if row['first_exit'] is not None],
            terminal_not_g=[a for a,row in zip(addresses, outcomes, strict=True) if row['terminal_label']!=-1],
            latest_settled=max(row['t_settled'] for row in outcomes),
            endpoints=dict(zip(addresses, outcomes, strict=True)))
    a, b = outputs.values()
    if any(a[key]!=b[key] for key in ('lost_g', 'terminal_not_g', 'settled_g')):
        raise RuntimeError('Solver disagreement in the 64-daughter confirmation')
    return outputs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', type=Path, default=OUTPUT)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    source_files = [hold.OUTPUT/f'{case}_{variant}.json' for case in S.CASES
                    for variant in hold.replay.VARIANTS]
    manifest = hold.OUTPUT/'registration.json'
    chemistry = S.B.read(manifest)['chemistry']
    write_json(args.output/'registration.json', dict(grid=GRID, bracket=[LOW, HIGH],
               order_margin=ORDER_MARGIN, protocol_sha256=S.B.sha(PROTOCOL),
               code_sha256=S.B.sha(Path(__file__)), source_hold_code_sha256=S.B.sha(Path(hold.__file__)),
               inputs={str(path):S.B.sha(path) for path in [manifest, *source_files]}))
    cohorts, thresholds = {}, {}
    failed = None
    for path in source_files:
        daughters = S.B.read(path)['daughters']
        for source, mapping in daughters.items():
            cohort = f'{path.stem}_{source}'
            cohorts[cohort] = mapping
            targets = sorted(a for a,row in mapping.items()
                             if row['methods']['BDF']['terminal_label']==1)
            if failed is None:
                failed = targets
            if targets != failed or len(targets) != 3 or len(mapping) != 64:
                raise ValueError('Changed baseline cohort or failed daughters')
            thresholds[cohort] = {}
            for a in targets:
                row = mapping[a]
                initial, sham = np.asarray(row['initial']), row['ligand']/hold.FRACTION
                by_method = {method:bracket(initial, sham, chemistry, method) for method in hold.METHODS}
                thresholds[cohort][a] = dict(sham=sham, brackets=by_method)
                if len({tuple(bounds) for bounds in by_method.values()})!=1:
                    raise RuntimeError(f'Solver disagrees on dose bracket for {a}')
            print(cohort, thresholds[cohort], flush=True)
    common = max(high for rows in thresholds.values() for a in rows.values()
                 for _,high in a['brackets'].values())
    write_json(args.output/'brackets.json', dict(thresholds=thresholds, proposed_grid_point=common))
    confirmed = {}
    for cohort, mapping in cohorts.items():
        confirmed[cohort] = {}
        for ticks in (common-1, common):
            results = confirmation(mapping, ticks, chemistry)
            confirmed[cohort][str(ticks)] = {method:{k:v for k,v in row.items() if k!='endpoints'}
                                             for method,row in results.items()}
            write_json(args.output/f'{cohort}_{ticks}.json', results)
    lower = [m for row in confirmed.values() for m in row[str(common-1)].values()]
    upper = [m for row in confirmed.values() for m in row[str(common)].values()]
    if any(m['terminal_not_g'] for m in upper) or not any(m['terminal_not_g'] for m in lower):
        raise RuntimeError('The full cohort did not confirm the minimum')
    write_json(args.output/'comparison.json', dict(minimum_grid_point=common, fraction=common/GRID,
               thresholds=thresholds, confirmed=confirmed))
    print('Verified common fraction', common/GRID, flush=True)


if __name__ == '__main__':
    main()
