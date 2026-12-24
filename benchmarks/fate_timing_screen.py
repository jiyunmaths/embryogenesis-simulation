"""Fate-timing screen: which change keeps fates unsettled until the cavity opens, and still gives two fates?

Protocol: docs/fate_timing_screen_protocol.md.  Live model in lens mode with pocket bodies, shell envelope law, wall
tension 0.34 mN/m, cavity ligand compartment (no decay), zygote to t = 30, step 0.125, histories 1311-1315.  Arms:

       base         the model default (first-cleavage cue 1e-4)
       cue_weak     cue 1e-6
       cue_none     no cue
       exchange_03  ligand exchange between cells x 0.3
       exchange_01  ligand exchange between cells x 0.1
       slow_genes   gene time constant x 10
       seal_gate    cells exchange ligand only once the outer junction ring is sealed
       leak         ligand lost to the medium through the unsealed outer surface (factor 10)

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
STUDY = 'fate-timing-screen-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/fate_timing_screen_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
DT, END, KEEP_FROM, DOMINANT = .125, 30., 0., .8
WATER_PL = 2.68
ARMS = dict(base={}, cue_weak=dict(cue=1e-6), cue_none=dict(cue=0.), exchange_03=dict(ligand_exchange=.3),
            exchange_01=dict(ligand_exchange=.1), slow_genes=dict(gene_time_scale=10.),
            seal_gate=dict(ligand_exchange_gate='seal'), leak=dict(ligand_leak=10.))
VARIANTS = ('cue_weak', 'cue_none', 'exchange_03', 'exchange_01', 'slow_genes', 'seal_gate', 'leak')
FORECASTS = dict(T1=.80, T2=.90, T3=.65, T4=.70, T5=.70, T6=.55, T7=.70, T8=.80, T9=.25, T10=.30, T12=.60)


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
    """Finished at t = 30 with a clean solver, closed water ledger, consistent envelope and no body on the surface."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and at(r['cells'], END) is not None)


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def labels(r, t=END):
    snap = at(r['cells'], t)
    return dict(zip(snap['addresses'], snap['labels']))


def changed(a, b):
    x, y = labels(a), labels(b)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def settle_time(r, share=.9):
    """Earliest time from which at least `share` of the final cells (through their ancestors) always carry
    their final label."""
    final = labels(r)
    when = None
    for snap in reversed(r['history']):
        have = dict(zip(snap['addresses'], snap['labels']))
        same = sum(next(v for a, v in have.items() if c.startswith(a)) == lab for c, lab in final.items())
        if same < share * len(final):
            break
        when = snap['t']
    return when


def undecided_at(r, t):
    """Fraction of cells undecided at the first recorded time at or after t."""
    snap = next((s for s in r['history'] if s['t'] >= t - 1e-9), None)
    return None if snap is None else sum(v == 0 for v in snap['labels']) / len(snap['labels'])


def card(r):
    n, g, u = r['end']['counts']
    opened = None if r['first'] is None else r['first']['t']
    settled = settle_time(r)
    two = n >= 8 and g >= 8
    late = opened is not None and settled is not None and settled >= opened
    return dict(counts=[n, g, u], two=two, settled=settled, opened=opened, late=late, success=two and late,
                undecided_at_opening=None if opened is None else undecided_at(r, opened),
                water_pl=r['end']['water'] * WATER_PL)


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s: table.get((arm, s))
    stats['complete'] = sum(complete(v) for v in table.values())
    stats['incomplete'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not complete(v))
    stats['reached'] = {'-'.join(map(str, k)): v.get('reached') for k, v in table.items()}
    stats['total'] = len(jobs())
    out['T1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    done = lambda *arms: all(complete(get(a, s)) for a in arms for s in SEEDS)
    cards = {arm: {s: card(get(arm, s)) for s in SEEDS} for arm in ARMS if done(arm)}
    stats['cards'] = cards
    count = lambda arm, k: sum(bool(v[k]) for v in cards[arm].values())
    later = lambda arm, by=0.: sum(cards[arm][s]['settled'] >= cards['base'][s]['settled'] + by and cards[arm][s]['settled'] > cards['base'][s]['settled']
                                   for s in SEEDS)
    if 'base' in cards:
        out['T2'] = all(v['two'] and not v['late'] for v in cards['base'].values())
        if 'cue_weak' in cards:
            out['T3'] = later('cue_weak', .5) >= 4
        if 'exchange_03' in cards:
            out['T5'] = later('exchange_03') >= 4
        if 'seal_gate' in cards:
            out['T8'] = later('seal_gate') == len(SEEDS)
    if 'cue_none' in cards:
        out['T4'] = count('cue_none', 'late') == 0
    if 'exchange_01' in cards:
        out['T6'] = count('exchange_01', 'two') <= 1
    if 'slow_genes' in cards:
        out['T7'] = count('slow_genes', 'two') == 0
    if 'seal_gate' in cards:
        out['T9'] = count('seal_gate', 'success') >= 3
    if 'leak' in cards:
        out['T10'] = count('leak', 'success') >= 3
    if all(a in cards for a in VARIANTS):
        out['T12'] = all(count(a, 'success') < 4 for a in VARIANTS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_fate_timing_screen.py', ROOT / 'tests/test_cavity_ligand.py',
             ROOT / 'reviews/2026-12-07-claude-fate-timing-screen-verify.py']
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
    """Plumbing outside the registered grid: history 1316 at step 0.5 to t = 30 in every arm, through summary and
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
