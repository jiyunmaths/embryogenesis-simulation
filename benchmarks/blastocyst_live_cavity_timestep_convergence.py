"""Timestep convergence of the developmental path of the live cavity model.

Protocol: docs/blastocyst_live_cavity_timestep_convergence_protocol.md.  Model: embryo/live_cavity.py with LiveCavityParams.archived().

Commands (from the repository root, PYTHONPATH=.):
    check      fast checks plus one short run through activation; prints completion only
    register   pin the files and write registration.json (once)
    run        gates, then every arm once, then scoring
    score      re-score from the saved runs
"""
import argparse
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-live-cavity-timestep-convergence-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_live_cavity_timestep_convergence_protocol.md'
ARCHIVE = ROOT / 'archive/study-reviews/2026-12-05-persistent-cavity-compartments/qualified/persistent/branches'
UNIFORM = dict(grn_clock=('BDF', 1e-9, 1e-11), slit_intervals=512)
SEEDS = (1314, 1315)
LADDER = (0.5, 0.25, 0.125, 0.0625)
CHECKPOINTS = (12., 18., 24., 30., 36., 42., 48.)
SHARE_TOL, WATER_TOL = 0.05, 0.05
FORECASTS = dict(T1=.15, T2=.15, T3=.85, T4=.65, T5=.35, T6=.50, T7=.50, T8=.40)
NOT_COMPARED = ('elapsed', 'params')


def tag(seed, dt):
    return f'L-{seed}-{dt:g}'


def arms():
    """Every run of the study: tag -> parameter changes on LiveCavityParams.archived()."""
    jobs = {tag(s, dt): dict(seed=s, dt=dt, **UNIFORM) for s in SEEDS for dt in LADDER}
    jobs['C1'] = dict(seed=1314, dt=.5, grn_clock=('Radau', 1e-8, 1e-10), slit_intervals=512)
    jobs['C2'] = dict(seed=1314, dt=.5, grn_clock=UNIFORM['grn_clock'], slit_intervals=256)
    jobs['H1'] = dict(seed=1314, dt=.25, hydraulic_fraction=.005, **UNIFORM)
    jobs['H2'] = dict(seed=1314, dt=.125, hydraulic_fraction=.02, **UNIFORM)
    jobs['P1'] = dict(seed=1314, dt=.125, cue=1e-4 * (1 + 1e-8), **UNIFORM)
    return jobs


GATES = {'G-0.5': dict(seed=1314, dt=.5), 'G-0.25': dict(seed=1314, dt=.25)}   # archived numerics


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ----------------------------------------------------------------------------- read-outs
def former(result):
    """Compartment name -> the contact it came from."""
    return {tuple(e['compartment']): tuple(e['old_contact']) for e in result.get('persistent_events', [])}


def leader(snapshot, origin):
    """Comparable identity of the leading pool: its contacts, compartments mapped to their origin."""
    return sorted({tuple(sorted(origin.get(tuple(pair), tuple(pair)))) for pair in snapshot['lead']})


def readout(result):
    origin = former(result)
    rows = {}
    for s in result['snapshots']:
        t = round(float(s['t']), 9)
        if t in CHECKPOINTS:
            rows[t] = dict(t=t, n=s['n'], wet=s['wet'], water=s['water'], share=s['share'],
                           clearance=s['lead_clearance'], leader=leader(s, origin),
                           centroid=s['pocket_centroid'], labels=dict(zip(s['addresses'], s['labels'])))
    return dict(rows=[rows[t] for t in CHECKPOINTS if t in rows], first_open=result['first_open'],
                first_wet=result['first_wet'], division=result['division'],
                qualified=not result['neck_failures'] and result['max_crossing'] == 0,
                neck_failures=len(result['neck_failures']), max_crossing=result['max_crossing'],
                elapsed=result.get('elapsed'), hydraulic_dt=result['hydraulic_dt'], clock=result['clock'])


def agree_at(a, b):
    """The registered agreement rule at one checkpoint; returns (agree, parts)."""
    same_leader = bool({tuple(x) for x in a['leader']} & {tuple(x) for x in b['leader']})
    if not a['wet'] and not b['wet']:
        same_leader = True
    share = abs((a['share'] or 0.) - (b['share'] or 0.)) <= SHARE_TOL
    wet = a['wet'] == b['wet']
    scale = max(abs(a['water']), abs(b['water']))
    water = scale == 0. or abs(a['water'] - b['water']) <= WATER_TOL * scale
    labels = a['labels'] == b['labels']
    parts = dict(leader=same_leader, share=share, wet=wet, water=water, labels=labels)
    return all(parts.values()), parts


def compare(a, b):
    """Agreement at every checkpoint and the horizon (latest t with agreement at all earlier ones)."""
    if a is None or b is None or not a['qualified'] or not b['qualified']:
        return None
    ra, rb = {r['t']: r for r in a['rows']}, {r['t']: r for r in b['rows']}
    horizon, alive, table = None, True, []
    loose_horizon, loose_alive = None, True          # reported only: the rule without the wet count
    for t in CHECKPOINTS:
        ok, parts = agree_at(ra[t], rb[t])
        table.append(dict(t=t, agree=ok, **parts, share_pp=100 * abs((ra[t]['share'] or 0) - (rb[t]['share'] or 0)),
                          wet_counts=[ra[t]['wet'], rb[t]['wet']]))
        alive = alive and ok
        if alive:
            horizon = t
        loose_alive = loose_alive and all(v for k, v in parts.items() if k != 'wet')
        if loose_alive:
            loose_horizon = t
    return dict(horizon=horizon, through_end=alive, table=table, horizon_without_wet_count=loose_horizon)


def verdict(pairs):
    """pairs: comparisons for (0.5,0.25), (0.25,0.125), (0.125,0.0625)."""
    fine, mid = pairs[-1], pairs[-2]
    if fine is None or mid is None:
        return 'unscored'
    if fine['through_end'] and mid['through_end']:
        return 'converged at 0.125'
    if fine['through_end']:
        return 'provisional at 0.0625'
    return 'not converged'


def score(runs):
    """Verdicts, attribution and forecasts from the read-outs of every arm (None = missing/failed)."""
    ok = lambda r: r is not None and r['qualified']
    ladders = {s: [compare(runs.get(tag(s, a)), runs.get(tag(s, b))) for a, b in zip(LADDER, LADDER[1:])]
               for s in SEEDS}
    verdicts = {s: verdict(ladders[s]) for s in SEEDS}
    out = {}
    out['T1'] = None if verdicts[1314] == 'unscored' else verdicts[1314] == 'converged at 0.125'
    out['T2'] = None if verdicts[1315] == 'unscored' else verdicts[1315] == 'converged at 0.125'
    all_ladder = [runs.get(tag(s, dt)) for s in SEEDS for dt in LADDER]
    if all(ok(r) for r in all_ladder):
        final = {s: [runs[tag(s, dt)]['rows'][-1]['labels'] for dt in LADDER] for s in SEEDS}
        out['T3'] = all(x == v[0] for v in final.values() for x in v)
    else:
        out['T3'] = None
    fine = {s: ladders[s][-1] for s in SEEDS}
    out['T4'] = None if None in fine.values() else all((c['horizon'] or 0.) >= 18. for c in fine.values())
    out['T5'] = None if fine[1314] is None else fine[1314]['through_end']
    coarse = runs.get(tag(1314, .5))
    out['T6'] = None if not ok(coarse) else coarse['rows'][-1]['share'] >= .8
    sub = {}
    for arm, base in (('C1', tag(1314, .5)), ('C2', tag(1314, .5)), ('H1', tag(1314, .25)),
                      ('H2', tag(1314, .125)), ('P1', tag(1314, .125))):
        a, b = runs.get(arm), runs.get(base)
        if ok(a) and ok(b):
            _, parts = agree_at(a['rows'][-1], b['rows'][-1])
            sub[arm] = dict(base=base, same_leader_48=parts['leader'], compare=compare(a, b))
        else:
            sub[arm] = None
    out['T7'] = None if sub['H1'] is None else sub['H1']['same_leader_48']
    out['T8'] = None if sub['P1'] is None else not sub['P1']['compare']['table'][-1]['agree']
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    held = sum((FORECASTS[k] >= .5) == v for k, v in scored.items())
    return dict(verdicts=verdicts, ladders=ladders, attribution=sub, outcomes=out, scored=len(scored),
                held=held, brier=brier,
                sensitive=None if sub['P1'] is None else not sub['P1']['compare']['table'][-1]['agree'])


# ----------------------------------------------------------------------------- running
def simulate(changes, end=48.):
    from embryo.live_cavity import LiveCavityParams, run
    return json.loads(json.dumps(run(LiveCavityParams.archived(end=end, **changes)), allow_nan=False))


def task(name, changes):
    """One arm, once.  Failures are saved, not retried."""
    path = OUT / 'runs' / f'{name}.json'
    if path.exists():
        raise FileExistsError(path)
    begin = time.monotonic()
    try:
        result = simulate(changes)
        (OUT / 'full' / f'{name}.json').write_text(json.dumps(result, allow_nan=False))
        saved = dict(name=name, changes=changes, readout=readout(result))
    except Exception as error:                                   # preserved as a failed run
        saved = dict(name=name, changes=changes, readout=None, error=repr(error))
    saved['wall'] = time.monotonic() - begin
    path.write_text(json.dumps(saved, indent=1, default=str))
    return name, saved.get('error')


def gate(name):
    """Exact reproduction of the archived run with the archived numerics."""
    changes = GATES[name]
    mine = simulate(changes)
    ref = json.loads((ARCHIVE / f"{changes['dt']:g}-1.json").read_text())
    keys = [k for k in mine if k in ref and k not in NOT_COMPARED]
    differ = [k for k in keys if mine[k] != ref[k]]
    return name, dict(compared=len(keys), differ=differ, passed=not differ and len(keys) >= 50)


def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', PROTOCOL,
             ROOT / 'tests/test_blastocyst_live_cavity_timestep_convergence.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             ROOT / 'embryo/extracellular_amount.py', ARCHIVE / '0.5-1.json', ARCHIVE / '0.25-1.json']
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        arms=arms(), gates=GATES, pins=pins()), indent=1))
    print('registered', STUDY)


def load_runs():
    runs = {}
    for name in arms():
        path = OUT / 'runs' / f'{name}.json'
        runs[name] = json.loads(path.read_text())['readout'] if path.exists() else None
    return runs


def cmd_score():
    summary = json.loads((OUT / 'summary.json').read_text()) if (OUT / 'summary.json').exists() else {}
    gates = summary.get('gates')
    if not gates or not all(g['passed'] for g in gates.values()):
        summary['score'] = None
    else:
        summary['score'] = score(load_runs())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1, default=str))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'summary.json').exists():
        raise FileExistsError('this study has already been run')
    for folder in ('runs', 'full'):
        (OUT / folder).mkdir(exist_ok=True)
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        gates = dict(f.result() for f in as_completed([pool.submit(gate, n) for n in GATES]))
        (OUT / 'summary.json').write_text(json.dumps(dict(gates=gates), indent=1))
        if not all(g['passed'] for g in gates.values()):
            print('gate failed; nothing scored', gates)
            return
        order = sorted(arms().items(), key=lambda kv: kv[1]['dt'] * kv[1].get('hydraulic_fraction', .01))
        for future in as_completed([pool.submit(task, n, c) for n, c in order]):
            print('finished', *future.result(), flush=True)
    summary = cmd_score()
    print(json.dumps(dict(gates=summary['gates'], verdicts=summary['score']['verdicts'],
                          outcomes=summary['score']['outcomes'], brier=summary['score']['brier']), indent=1))


def cmd_check():
    """Exercises a full loop past activation with the new parameters; reports completion only."""
    changes = dict(seed=1314, dt=.5, hydraulic_fraction=.02, **UNIFORM)
    result = simulate(changes, end=19.)
    assert result['clock'] == ['BDF', 1e-9, 1e-11] and result['hydraulic_dt'] == .01
    rows = readout(dict(result, snapshots=result['snapshots']))['rows']
    assert [r['t'] for r in rows] == [12., 18.]
    print('check completed: run past activation, read-out built (no outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for name in ('check', 'register', 'score'):
        sub.add_parser(name)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
