"""Identity step convergence: are cell identities at t = 18 converged in the developmental timestep?

Protocol: docs/blastocyst_identity_step_convergence_protocol.md.  Runs the live model in lens mode from
the zygote to t = 18.  The pump starts at t = 18, so no water exists: this tests the cell and gene model.

Arms:  default clock at dt 0.25, 0.125, 0.0625, 0.03125 for histories 1311-1315;
       at dt 0.125, a tighter BDF clock and a Radau clock for histories 1314 and 1315.

Commands: check, register, run, score.
"""
import argparse
import hashlib
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-identity-step-convergence-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_identity_step_convergence_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
STABLE, TARGET = (1311, 1312, 1313, 1314), 1315
DTS = (.25, .125, .0625, .03125)
FINEST = DTS[-1]
CLOCKS = dict(default=None, tight=('BDF', 1e-11, 1e-13), radau=('Radau', 1e-10, 1e-12))
CLOCK_SEEDS, CLOCK_DT = (1314, 1315), .125
END = 18.
STAGES = (6., 9., 12., 15., 18.)
FORECASTS = dict(C1=.80, C2=.50, C3=.55, C4=.70, C5=.60, C6=.50, C7=.65, C8=.50)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    out = [dict(seed=s, dt=d, clock='default') for s in SEEDS for d in DTS]
    out += [dict(seed=s, dt=CLOCK_DT, clock=c) for s in CLOCK_SEEDS for c in ('tight', 'radau')]
    return out


def name(job):
    return f"{job['seed']}-dt{job['dt']:g}-{job['clock']}"


def summarize(result, stages=STAGES):
    snaps = {round(s['t'], 9): s for s in result['snapshots']}
    return dict(stages={f'{t:g}': dict(n=snaps[t]['n'], addresses=snaps[t]['addresses'], labels=snaps[t]['labels'],
                                       inner=snaps[t]['inner'], state=snaps[t]['state'], counts=snaps[t]['counts'])
                        for t in stages if t in snaps},
                clock=result['clock'], water=float(result['snapshots'][-1]['water']))


def simulate(job, end=END):
    from embryo import live_cavity as lc
    return lc.run(lc.LiveCavityParams.lens(seed=job['seed'], dt=job['dt'], end=end, grn_clock=CLOCKS[job['clock']]))


def task(job):
    begin = time.monotonic()
    try:
        out = summarize(simulate(job))
    except Exception as error:                               # preserved as a failed run
        out = dict(error=repr(error), traceback=traceback.format_exc()[-2000:])
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), out['wall'], out.get('error', '')


# ----------------------------------------------------------------------------- scoring
def valid(r):
    return r is not None and 'error' not in r and '18' in r['stages'] and r['stages']['18']['n'] == 64 and r['water'] == 0.


def by_address(r, stage, field):
    s = r['stages'][stage]
    return dict(zip(s['addresses'], s[field]))


def differing(a, b, stage='18', field='labels'):
    """Addresses whose ``field`` differs between two runs at a stage."""
    x, y = by_address(a, stage, field), by_address(b, stage, field)
    if set(x) != set(y):
        return None
    return sorted(k for k in x if x[k] != y[k])


def contrast_gap(a, b, stage='18'):
    """Largest difference in log(N/G) over cells."""
    x, y = by_address(a, stage, 'state'), by_address(b, stage, 'state')
    f = lambda v: np.log(max(v[0], 1e-300) / max(v[1], 1e-300))
    return float(max(abs(f(x[k]) - f(y[k])) for k in x))


def score(table):
    get = lambda s, d, c='default': table.get((s, d, c))
    out, stats = dict.fromkeys(FORECASTS), dict(valid=sum(valid(v) for v in table.values()), total=len(jobs()))
    grid_ok = lambda seeds: all(valid(get(s, d)) for s in seeds for d in DTS)
    diff = {}
    for s in SEEDS:
        if all(valid(get(s, d)) for d in DTS):
            diff[s] = {d: differing(get(s, d), get(s, FINEST)) for d in DTS[:-1]}
    stats['label_differences'] = {str(s): {f'{d:g}': None if v is None else len(v) for d, v in x.items()} for s, x in diff.items()}
    if grid_ok(STABLE):
        out['C1'] = all(diff[s][d] == [] for s in STABLE for d in DTS[:-1])
        gaps = {s: contrast_gap(get(s, DTS[-2]), get(s, FINEST)) for s in STABLE}
        stats['contrast_gap'] = {str(s): v for s, v in gaps.items()}
        out['C6'] = all(v < .05 for v in gaps.values())
    if grid_ok([TARGET]):
        d = diff[TARGET]
        counts = [len(d[x]) for x in DTS[:-1]]
        out['C2'] = counts[-1] == 0
        out['C3'] = counts[0] >= counts[1] >= counts[2]
        union = sorted(set().union(*d.values()))
        stats['target_union'] = union
        out['C5'] = len(union) <= 4
        early = differing(get(TARGET, DTS[0]), get(TARGET, FINEST), '12')
        stats['target_early'] = None if early is None else len(early)
        out['C7'] = early is not None and len(early) >= 1
        stats['target_contrast_gap'] = contrast_gap(get(TARGET, DTS[-2]), get(TARGET, FINEST))
    clocks = [(get(s, CLOCK_DT), get(s, CLOCK_DT, c)) for s in CLOCK_SEEDS for c in ('tight', 'radau')]
    if all(valid(a) and valid(b) for a, b in clocks):
        stats['clock_differences'] = [len(differing(a, b)) for a, b in clocks]
        out['C4'] = all(n == 0 for n in stats['clock_differences'])
    if grid_ok(SEEDS):
        inner = {s: [len(differing(get(s, d), get(s, FINEST), field='inner')) for d in DTS[:-1]] for s in SEEDS}
        stats['inner_differences'] = {str(s): v for s, v in inner.items()}
        out['C8'] = all(n == 0 for v in inner.values() for n in v)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_identity_step_convergence.py']
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        jobs=len(jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    table = {}
    for job in jobs():
        path = OUT / 'runs' / f'{name(job)}.json'
        if path.exists():
            table[(job['seed'], job['dt'], job['clock'])] = json.loads(path.read_text())
    return table


def cmd_score():
    summary = score(load_table())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in sorted(jobs(), key=lambda j: j['dt'])]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score(), indent=1))


def cmd_check():
    """One full run outside the registered grid, through read-out; prints timing only."""
    begin = time.monotonic()
    out = summarize(simulate(dict(seed=1316, dt=.5, clock='tight'), end=9.), stages=(6., 9.))
    json.dumps(out)
    assert set(out['stages']) == {'6', '9'} and out['water'] == 0.
    print(f'check completed in {time.monotonic() - begin:.1f} s (no outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=10)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
