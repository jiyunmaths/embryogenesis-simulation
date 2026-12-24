"""Fate-response study: how do settled fates respond when the ligand signal is blocked or supplied, and do they return?

Protocol: docs/fate_response_protocol.md.  Live model in lens mode with pocket bodies, shell envelope law, wall tension
0.34 mN/m, cavity ligand compartment (no decay), zygote to t = 42, step 0.125, histories 1311-1315.  A treatment
changes only the ligand level the genes read (gain * level + offset) during a time window.  Arms:

       control
       block_late         reading blocked (gain 0) from t = 24 to the end
       half_late          reading halved from t = 24 to the end
       block_pulse1       blocked for t = 24-25
       block_pulse6       blocked for t = 24-30
       add_late           reading raised by 3 from t = 24 to the end
       add_pulse6         raised by 3 for t = 24-30
       block_early_pulse  blocked for t = 8-16, before fates appear and before the cavity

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
STUDY = 'fate-response-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/fate_response_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
DT, END, RELEASE, KEEP_FROM, DOMINANT = .125, 42., 30., 0., .8
WATER_PL = 2.68
FAR = 1e9
ARMS = dict(control={},
            block_late=dict(signal_treatment=((24., FAR, 0., 0.),)),
            half_late=dict(signal_treatment=((24., FAR, .5, 0.),)),
            block_pulse1=dict(signal_treatment=((24., 25., 0., 0.),)),
            block_pulse6=dict(signal_treatment=((24., 30., 0., 0.),)),
            add_late=dict(signal_treatment=((24., FAR, 1., 3.),)),
            add_pulse6=dict(signal_treatment=((24., 30., 1., 3.),)),
            block_early_pulse=dict(signal_treatment=((8., 16., 0., 0.),)))
FORECASTS = dict(R1=.80, R2=.85, R3=.75, R4=.50, R5=.25, R6=.85, R7=.60, R8=.35, R9=.55, R10=.70, R11=.40, R12=.80)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    return [dict(arm=a, seed=s) for a in ARMS for s in SEEDS]


def key(job):
    return job['arm'], job['seed']


def name(job):
    return f"{job['arm']}-{job['seed']}"


def settings(job):
    return {**dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34,
                   cavity_ligand='compartment', cavity_ligand_decay=0.), **ARMS[job['arm']]}


def simulate(job, end=END, dt=DT):
    """Returns (result or None, model, error text)."""
    from embryo import live_cavity as lc
    from embryo import pocket_body as pb
    model = pb.BodyCavity(lc.LiveCavityParams.lens(seed=job['seed'], dt=dt, end=end, **settings(job)))
    try:
        return model.run(), model, None
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:]


def summarize(result, model, error):
    snapshots = result['snapshots'] if result else model.snapshots
    cells = [dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'], water=s['water'])
             for s in snapshots if s['n'] == 64 and abs(s['t'] % 1.) < 1e-9]
    history = [dict(t=s['t'], addresses=s['addresses'], labels=s['labels']) for s in snapshots]
    trace = [dict(t=r['t'], bodies=[dict(id=b['id'], water=b['water'], cells=b['cells'], near_um=b['near_um'], far_um=b['far_um'],
                                         pressure_pa=b['pressure_pa']) for b in r['bodies']])
             for r in model.body_trace if r['bodies'] and abs(r['t'] % 1.) < 1e-9]
    out = dict(reached=snapshots[-1]['t'] if snapshots else None, cells=cells, history=history, trace=trace,
               ligand=[x for x in model.ligand_trace if abs(x['t'] % 1.) < 1e-9], body_log=model.body_log)
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], wet=last['wet'], share=last['share'], lead=last['lead'], counts=last['counts']),
               first=events[0] if events else None, opens=sum(e['event'] == 'open' for e in events),
               ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(*simulate(job))
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), out['wall'], out.get('error', '')[:200]


# ----------------------------------------------------------------------------- scoring
def complete(r):
    """Finished at t = 42 with a clean solver, closed water ledger, consistent envelope and no body on the surface."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.
            and at(r['cells'], END) is not None and at(r['cells'], RELEASE) is not None)


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def labels(r, t=END):
    snap = at(r['cells'], t)
    return dict(zip(snap['addresses'], snap['labels']))


def counts(r, t=END):
    v = list(labels(r, t).values())
    return [v.count(1), v.count(-1), v.count(0)]


def changed(a, b, t=END):
    x, y = labels(a, t), labels(b, t)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def two(r, t=END):
    n, g, _ = counts(r, t)
    return n >= 8 and g >= 8


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s: table.get((arm, s))
    stats['complete'] = sum(complete(v) for v in table.values())
    stats['incomplete'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not complete(v))
    stats['reached'] = {'-'.join(map(str, k)): v.get('reached') for k, v in table.items()}
    stats['total'] = len(jobs())
    out['R1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    done = lambda *arms: all(complete(get(a, s)) for a in arms for s in SEEDS)
    for arm in ARMS:
        if done(arm):
            stats[f'counts_release_{arm}'] = {s: counts(get(arm, s), RELEASE) for s in SEEDS}
            stats[f'counts_end_{arm}'] = {s: counts(get(arm, s)) for s in SEEDS}
            stats[f'water_pl_{arm}'] = {s: get(arm, s)['end']['water'] * WATER_PL for s in SEEDS}
            if done('control'):
                stats[f'changed_{arm}'] = {s: len(changed(get(arm, s), get('control', s))) for s in SEEDS}
    every = lambda arm, f: all(f(get(arm, s)) for s in SEEDS)
    some = lambda arm, f, k: sum(bool(f(get(arm, s))) for s in SEEDS) >= k
    same = lambda arm, k: sum(stats[f'changed_{arm}'][s] <= 16 for s in SEEDS) >= k      # at least 75% of 64 cells as in control
    if done('block_late'):
        out['R2'] = every('block_late', lambda r: counts(r)[0] >= 60)
        if done('control'):
            out['R12'] = all(abs(get('block_late', s)['end']['water'] / get('control', s)['end']['water'] - 1.) <= .05 for s in SEEDS)
    if done('add_late'):
        out['R3'] = every('add_late', lambda r: counts(r)[1] >= 60)
    if done('half_late', 'control'):
        out['R4'] = sum(v >= 8 for v in stats['changed_half_late'].values()) >= 4
    if done('block_pulse1', 'control'):
        out['R5'] = all(v <= 2 for v in stats['changed_block_pulse1'].values())
    if done('block_pulse6'):
        out['R6'] = every('block_pulse6', lambda r: counts(r, RELEASE)[0] >= 60)
        out['R7'] = some('block_pulse6', two, 4)
        if done('control'):
            out['R8'] = same('block_pulse6', 4)
    if done('add_pulse6'):
        out['R9'] = some('add_pulse6', two, 4)
    if done('block_early_pulse'):
        out['R10'] = every('block_early_pulse', two)
        if done('control'):
            out['R11'] = same('block_early_pulse', 4)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_fate_response.py', ROOT / 'tests/test_cavity_ligand.py', ROOT / 'tests/test_body_division.py', ROOT / 'tests/test_signal_treatment.py',
             ROOT / 'reviews/2026-12-07-claude-fate-response-verify.py']
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        jobs=len(jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    table = {}
    for job in jobs():
        path = OUT / 'runs' / f'{name(job)}.json'
        if path.exists():
            table[key(job)] = json.loads(path.read_text())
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
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score(), indent=1))


def check_one(arm):
    job = dict(arm=arm, seed=1316)
    out = summarize(*simulate(job, dt=.5))
    out['job'] = job
    return arm, json.loads(json.dumps(out))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5 to t = 42 in every arm, through summary and
    scoring.  Reports only whether each run finished; no outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(len(ARMS)) as pool:
        made = dict(pool.map(check_one, ARMS))
    for arm, out in made.items():
        print(arm, 'finished' if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    table = {key(j): dict(made[j['arm']], job=j) for j in jobs()}
    result = score(table)
    assert all('error' not in v for v in made.values())
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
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
