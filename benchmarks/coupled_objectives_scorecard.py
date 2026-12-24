"""Coupled-objectives scorecard: identity, signalling and shape scored from the same runs, and each link removed in turn.

Protocol: docs/coupled_objectives_scorecard_protocol.md.  Live model in lens mode with pocket bodies, shell envelope
law, wall tension 0.34 mN/m, cavity ligand compartment (no decay), zygote to t = 42, step 0.125, histories
1311-1315 and 1317-1321.  Arms:

       full              every coupling on (the model default)
       no_cavity         pump off: no cavity (cavity -> signalling, identity)
       no_fate_feedback  fates do not act on mechanics or water (identity -> shape)
       isolated          no ligand passes between cells or through the cavity (signalling between cells)
       mixed             ligand exchange between cells x 100: position no longer matters (shape -> signalling)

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
STUDY = 'coupled-objectives-scorecard-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/coupled_objectives_scorecard_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315, 1317, 1318, 1319, 1320, 1321)
DT, END, KEEP_FROM, DOMINANT = .125, 42., 17.5, .8
NEAR_UM, FAR_UM = 8., 20.
WATER_PL = 2.68
ARMS = dict(full={}, no_cavity=dict(pump_stall_pa=0.), no_fate_feedback=dict(identity_feedback=False),
            isolated=dict(ligand_exchange=0., cavity_exchange=0.), mixed=dict(ligand_exchange=100.))
FORECASTS = dict(C1=.60, C2=.85, C3=.75, C4=.80, C5=.70, C6=.70, C7=.85, C8=.70, C9=.70, C10=.70, C11=.70, C12=.70,
                 C13=.60, C14=.70, C15=.70)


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
             for s in snapshots if s['t'] >= KEEP_FROM and abs(s['t'] % 1.) < 1e-9]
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
    """Finished at t = 42 with a clean solver, closed water ledger, consistent envelope and no body on the surface;
    no water in `no_cavity`."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    clean = (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
             and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and at(r['cells'], END) is not None)
    if r['job']['arm'] == 'no_cavity':
        return clean and r['end']['water'] == 0. and r['first'] is None
    return clean


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def labels(r, t=END):
    snap = at(r['cells'], t)
    return dict(zip(snap['addresses'], snap['labels']))


def ligand(r, t=END):
    snap = at(r['cells'], t)
    return {a: row[2] for a, row in zip(snap['addresses'], snap['state'])}


def changed(a, b, t=END):
    x, y = labels(a, t), labels(b, t)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def cavity(r, t=END):
    """The one dominant cavity body at t, or None."""
    row, lead_ = at(r['trace'], t), r['end']['lead']
    if row is None or len(lead_) != 1 or not str(lead_[0]).startswith('B') or r['end']['share'] < DOMINANT:
        return None
    return max(row['bodies'], key=lambda b: b['water'])


def one_side(r):
    b = cavity(r)
    return b is not None and b['near_um'] <= NEAR_UM and b['far_um'] >= FAR_UM


def lining(r):
    """GATA6-high fraction among the cells facing the cavity minus that among the rest (0 with no cavity)."""
    b = cavity(r)
    if b is None:
        return 0.
    face, lab = set(b['cells']), labels(r)
    inside = [v == -1 for c, v in lab.items() if c in face]
    outside = [v == -1 for c, v in lab.items() if c not in face]
    if not inside or not outside:
        return 0.
    return sum(inside) / len(inside) - sum(outside) / len(outside)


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


def mixed_clones(r, depth=3):
    """Number of the eight third-generation clones holding both NANOG-high and GATA6-high cells."""
    groups = {}
    for c, v in labels(r).items():
        groups.setdefault(c[:depth], set()).add(v)
    return sum({1, -1} <= v for v in groups.values())


def secretor_gap(r):
    """Mean own-site ligand of NANOG-high cells minus that of GATA6-high cells (None if either is absent)."""
    lab, f = labels(r), ligand(r)
    hi, lo = [f[c] for c in lab if lab[c] == 1], [f[c] for c in lab if lab[c] == -1]
    return sum(hi) / len(hi) - sum(lo) / len(lo) if hi and lo else None


def ligand_shift(a, b):
    """Median over cells of |own-site ligand in a / in b - 1|."""
    x, y = ligand(a), ligand(b)
    d = sorted(abs(x[c] / y[c] - 1.) for c in x)
    return .5 * (d[len(d) // 2] + d[(len(d) - 1) // 2])


def first_pair(r):
    return None if r['first'] is None else sorted(r['first']['pair'])


def card(r):
    """One run's scorecard."""
    n, g, u = r['end']['counts']
    b = cavity(r)
    opened = None if r['first'] is None else r['first']['t']
    settled = settle_time(r)
    return dict(counts=[n, g, u], both=n >= 8 and g >= 8, settled=settled, mixed_clones=mixed_clones(r),
                secretor_gap=secretor_gap(r), ligand_mean=sum(ligand(r).values()) / len(ligand(r)),
                opened=opened, water_pl=r['end']['water'] * WATER_PL, one_cavity=b is not None, one_side=one_side(r),
                near_um=None if b is None else b['near_um'], far_um=None if b is None else b['far_um'],
                settled_before_opening=settled is not None and opened is not None and settled < opened,
                lining=lining(r))


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s: table.get((arm, s))
    stats['complete'] = sum(complete(v) for v in table.values())
    stats['incomplete'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not complete(v))
    stats['reached'] = {'-'.join(map(str, k)): v.get('reached') for k, v in table.items()}
    stats['total'] = len(jobs())
    out['C1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    done = lambda *arms: all(complete(get(a, s)) for a in arms for s in SEEDS)
    cards = {arm: {s: card(get(arm, s)) for s in SEEDS} for arm in ARMS if done(arm)}
    stats['cards'] = cards
    if 'full' in cards:
        c = cards['full']
        count = lambda k: sum(bool(v[k]) for v in c.values())
        out['C2'] = count('both') == len(SEEDS)
        out['C3'] = count('one_side') >= 8
        out['C4'] = count('settled_before_opening') >= 8
        out['C5'] = sum(v['mixed_clones'] == 0 for v in c.values()) >= 8
        out['C6'] = sum(v['lining'] > 0. for v in c.values()) >= 7
        out['C15'] = all(v['secretor_gap'] is not None and v['secretor_gap'] > 0. for v in c.values())
    effect = {}
    for arm in ARMS:
        if arm != 'full' and done(arm, 'full'):
            effect[arm] = {s: dict(
                cells_changed=len(changed(get(arm, s), get('full', s))),
                ligand_shift=ligand_shift(get(arm, s), get('full', s)),
                water_ratio=(get(arm, s)['end']['water'] / get('full', s)['end']['water'] if get('full', s)['end']['water'] > 0. else None),
                same_first_contact=first_pair(get(arm, s)) == first_pair(get('full', s)),
                same_side=cards[arm][s]['one_side'] == cards['full'][s]['one_side']) for s in SEEDS}
    stats['effect'] = effect
    near = lambda arm: all(v['water_ratio'] is not None and abs(v['water_ratio'] - 1.) <= .10 for v in effect[arm].values())
    many = lambda arm: sum(v['cells_changed'] >= 8 for v in effect[arm].values()) >= 8
    if 'no_cavity' in effect:
        out['C7'] = all(v['cells_changed'] == 0 for v in effect['no_cavity'].values())
    if 'no_fate_feedback' in effect:
        e = effect['no_fate_feedback']
        out['C8'] = sum(not v['same_first_contact'] for v in e.values()) >= 7
        out['C9'] = all(v['cells_changed'] <= 2 for v in e.values())
        mean = lambda arm: sum(v['lining'] for v in cards[arm].values()) / len(SEEDS)
        out['C10'] = mean('no_fate_feedback') < mean('full')
        out['C14'] = near('no_fate_feedback')
    if 'isolated' in effect:
        out['C11'] = many('isolated')
    if 'mixed' in effect:
        out['C12'] = many('mixed')
    if 'isolated' in effect and 'mixed' in effect:
        out['C13'] = near('isolated') and near('mixed')
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_coupled_objectives_scorecard.py', ROOT / 'tests/test_cavity_ligand.py',
             ROOT / 'reviews/2026-12-07-claude-coupled-scorecard-verify.py']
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
    assert all('error' not in v for v in made.values())
    for arm in ('no_cavity', 'no_fate_feedback'):           # these share the history of `full` until the first division
        assert made[arm]['history'][0] == made['full']['history'][0]
    result = score({key(j): dict(made[j['arm']], job=j) for j in jobs()})
    assert all(v is not None for k, v in result['outcomes'].items() if k != 'C1'), 'a forecast could not be scored'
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
