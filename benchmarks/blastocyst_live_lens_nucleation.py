"""Live lens nucleation: does one-site selection survive moving cells, and is the path converged in timestep?

Protocol: docs/blastocyst_live_lens_nucleation_protocol.md.  Runs the live cavity model in its lens-law
water mode (embryo/live_cavity.py, LiveCavityParams.lens) from the zygote to t = 22.

Configurations:
    base     polar pump, 50 nm gap, equal seeds, no junction barrier
    sealed   polar pump, 50 nm gap, 3% seed spread, outer-outer opening pressure doubled
    narrow   polar pump, 20 nm gap, equal seeds, no junction barrier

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

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-live-lens-nucleation-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_live_lens_nucleation_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
DTS = (.25, .125)
FINE = .125
END = 22.
MARK = 21.
CONFIGS = dict(base=dict(), sealed=dict(seed_spread=.03, junction_barrier=2.), narrow=dict(gap_nm=20.))
FORECASTS = dict(L1=.75, L2=.70, L3=.55, L4=.80, L5=.65, L6=.55, L7=.85, L8=.70, L9=.50)
SELECT_SHARE = .8
TIME_TOLERANCE = .1


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    return [dict(seed=s, config=c, dt=d) for s in SEEDS for c in CONFIGS for d in DTS]


def name(job):
    return f"{job['seed']}-{job['config']}-dt{job['dt']:g}"


def row_at(trace, t):
    return next((r for r in trace if abs(r['t'] - t) < 1e-9), None)


def summarize(result):
    """The scored read-outs of one live run."""
    trace, events = result['lens_trace'], result['lens_events']
    opens = [e for e in events if e['event'] == 'open']
    crossed = next((r['t'] for r in trace if r['crossing']), None)
    snaps = {round(s['t'], 9): s for s in result['snapshots']}
    return dict(first=opens[0] if opens else None, opened=len({tuple(e['pair']) for e in opens}),
                closures=sum(e['event'] == 'close' for e in events), first_crossing=crossed,
                mark=row_at(trace, MARK), end=row_at(trace, END), budget_error=max(result['water_salt_error']),
                status=result['lens_status'], dropped_pl=result['lens_dropped_pl'],
                reallocated_pl=result['reallocated_pl'], remap_events=len(result['retaining_remap_events']),
                labels_18=snaps[18.]['labels'], labels_end=snaps[END]['labels'], addresses=snaps[END]['addresses'],
                trace=trace, events=events)


def simulate(job, end=END, **extra):
    from embryo import live_cavity as lc
    params = lc.LiveCavityParams.lens(seed=job['seed'], dt=job['dt'], end=end, **{**CONFIGS[job['config']], **extra})
    return lc.run(params)


def task(job):
    begin = time.monotonic()
    try:
        out = summarize(simulate(job))
    except Exception as error:                               # preserved as a failed run
        out = dict(error=repr(error), traceback=traceback.format_exc()[-2000:])
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out, indent=1))
    return name(job), out['wall'], out.get('error', '')


# ----------------------------------------------------------------------------- scoring
def valid(r):
    return r is not None and 'error' not in r and r['budget_error'] < 1e-8 and not r['status'] \
        and r['mark'] is not None and r['end'] is not None


def pair(r):
    return tuple(r['first']['pair']) if valid(r) and r['first'] else None


def score(table):
    get = lambda s, c, d: table.get((s, c, d))
    ok = {k: valid(v) for k, v in table.items()}
    out = dict.fromkeys(FORECASTS)
    out['L1'] = len(table) == len(jobs()) and all(ok.values())
    both = lambda c: [s for s in SEEDS if valid(get(s, c, DTS[0])) and valid(get(s, c, DTS[1]))]
    fine = lambda c: [get(s, c, FINE) for s in SEEDS if valid(get(s, c, FINE))]
    same_pair = lambda c: sum(pair(get(s, c, DTS[0])) is not None and pair(get(s, c, DTS[0])) == pair(get(s, c, DTS[1]))
                              for s in both(c))
    stats = dict(valid=sum(ok.values()), same_pair={c: same_pair(c) for c in CONFIGS}, usable={c: len(both(c)) for c in CONFIGS})
    if len(both('sealed')) >= 4:
        out['L2'] = same_pair('sealed') >= 4
        opener = [r['first']['kind'] for r in fine('sealed') if r['first']]
        stats['sealed_outer_inner'] = sum(k == 1 for k in opener)
        out['L5'] = stats['sealed_outer_inner'] >= 4
    if len(both('base')) >= 4:
        out['L3'] = same_pair('base') <= 3
        same_labels = sum(get(s, 'base', DTS[0])['labels_end'] == get(s, 'base', DTS[1])['labels_end'] for s in both('base'))
        stats['same_labels'] = same_labels
        out['L9'] = same_labels >= 4
    single = [r['end']['share'] >= SELECT_SHARE for c in ('base', 'sealed') for r in fine(c)]
    if len(single) >= 8:
        stats['single'] = sum(single)
        out['L4'] = all(single)
    if len(fine('narrow')) >= 4:
        stats['narrow_open'] = [r['end']['open'] for r in fine('narrow')]
        out['L6'] = sum(n >= 3 for n in stats['narrow_open']) >= 4
    if len(fine('base')) >= 4:
        runs = [get(s, 'base', d) for s in SEEDS for d in DTS if valid(get(s, 'base', d))]
        out['L7'] = all(r['first_crossing'] is not None for r in runs)
    pairs = [(get(s, c, DTS[0]), get(s, c, DTS[1])) for c in CONFIGS for s in both(c)]
    if len(pairs) >= 12:
        gaps = [abs(a['first']['t'] - b['first']['t']) if a['first'] and b['first'] else None for a, b in pairs]
        stats['max_opening_time_gap'] = max((g for g in gaps if g is not None), default=None)
        out['L8'] = all(g is not None and g <= TIME_TOLERANCE for g in gaps)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_live_lens_nucleation.py', ROOT / 'tests/test_lens_hydraulics.py']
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
            table[(job['seed'], job['config'], job['dt'])] = json.loads(path.read_text())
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
    order = sorted(jobs(), key=lambda j: j['dt'])               # slow runs first
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score(), indent=1))


def cmd_check():
    """One full live run outside the registered grid, through opening and read-out; prints timing only."""
    begin = time.monotonic()
    job = dict(seed=1316, config='sealed', dt=.5)
    out = summarize(simulate(job, end=END, pump_ramp_s=900., gap_nm=30., seed_spread=.05))
    json.dumps(out)
    assert out['mark'] is not None and out['end'] is not None and out['first'] is not None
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
