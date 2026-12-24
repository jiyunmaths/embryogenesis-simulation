"""Coupled model against the open calibration litters of the Saiz 2016 stage-response benchmark.

Protocol: docs/saiz_coupled_calibration_protocol.md.  Benchmark: benchmarks/stage_response/README.md (not edited here).
Only the four calibration litters (treatment begun at 32-64 and 64-90 cells) are read.  The evaluation litters
(90-120 and >120 cells) stay closed: this file reads `calibration_embryos.json` and `split.json` only, and of
`split.json` only the calibration records.

Live model in lens mode with pocket bodies, shell envelope law, wall tension 0.34 mN/m, cavity ligand compartment
(no decay), step 0.125, histories 1311-1315.  The inhibitor is a factor on the ligand level genes read, from the
litter's start time to its end.  Arms:

       control        no treatment, read at each litter's end time
       block          reading blocked (factor 0); the declared primary prediction
       half           reading halved (factor 0.5)
       control_slow   no treatment, gene time constant times 10
       block_slow     reading blocked, gene time constant times 10 (effect taken against control_slow)

Stage and time map, fixed before any run: a litter starts when the model holds as many cells as the litter's
untreated starting littermates on average (model count interpolated between divisions; past 64 cells extended at the
model's last doubling time), and 1.6 hours pass per model time unit (one 32-to-64 doubling, 7.5 units, taken as 12 h).

Commands: check, register, run, score.
"""
import argparse
import hashlib
import json
import math
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'saiz-coupled-calibration-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared')
DATA_PINS = {'calibration_embryos.json': '35b891a23eceb44c5e94f2205c88db3f8b47e7d1090a00843439a7070d793741',
             'split.json': '8e12f44075ec736e9869e4728736eaeee6d50c1a08b3de3e3ef1d34b94b291c2'}
PROTOCOL = ROOT / 'docs/saiz_coupled_calibration_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
DT, FAR, HOURS_PER_UNIT, DOUBLING, MARGIN = .125, 1e9, 1.6, 7.5, .10
# model cell count against time (the same in every history): (time the count is first held, count)
CLOCK = ((9.125, 32), (9.625, 36), (10.625, 40), (11.625, 44), (12.625, 48), (13.625, 52), (14.625, 56), (15.625, 60), (16.625, 64))
# litter: (benchmark stage, exposure hours, mean total cell count of the untreated starting littermates)
LITTERS = {'041114_R5': ('R5', 29., 37.5), '072814_R3P': ('R5', 24., 46.), '032514_R4': ('R3', 20., 82.5), '051514_R3': ('R3', 24., 232. / 3.)}
TREATED = dict(block=dict(gain=0., control='control'), half=dict(gain=.5, control='control'),
               block_slow=dict(gain=0., control='control_slow', gene_time_scale=10.))
CONTROLS = dict(control={}, control_slow=dict(gene_time_scale=10.))
FORECASTS = dict(S1=.85, S2=.90, S3=.03, S4=.45, S5=.93, S6=.04, S7=.05, S8=.60, S9=.85, S10=.50, S11=.50, S12=.40,
                 S13=.60, S14=.85, S15=.03)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def on_grid(t, dt):
    return round(t / dt) * dt


def stage_time(cells):
    """Model time at which the model holds `cells` cells."""
    if cells >= 64:
        return CLOCK[-1][0] + DOUBLING * math.log2(cells / 64.)
    for (t0, n0), (t1, n1) in zip(CLOCK, CLOCK[1:]):
        if n0 <= cells <= n1:
            return t0 + (t1 - t0) * (cells - n0) / (n1 - n0)
    raise ValueError('stage outside the map')


def window(litter, dt=DT):
    _, hours, cells = LITTERS[litter]
    start = on_grid(stage_time(cells), dt)
    return start, on_grid(start + hours / HOURS_PER_UNIT, dt)


def jobs():
    out = [dict(arm=a, litter=None, seed=s) for a in CONTROLS for s in SEEDS]
    return out + [dict(arm=a, litter=l, seed=s) for a in TREATED for l in LITTERS for s in SEEDS]


def key(job):
    return job['arm'], job['litter'], job['seed']


def name(job):
    return '-'.join(str(x) for x in key(job) if x is not None)


def plan(job, dt=DT):
    """(model settings, end time, times at which cells are recorded)."""
    base = dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34,
                cavity_ligand='compartment', cavity_ligand_decay=0.)
    if job['litter'] is None:
        marks = sorted({t for l in LITTERS for t in window(l, dt)})
        return {**base, **CONTROLS[job['arm']]}, marks[-1], marks
    arm = TREATED[job['arm']]
    start, end = window(job['litter'], dt)
    extra = {k: v for k, v in arm.items() if k == 'gene_time_scale'}
    return {**base, **extra, 'signal_treatment': ((start, FAR, arm['gain'], 0.),)}, end, [start, end]


def simulate(job, dt=DT):
    """Returns (result or None, model, error text)."""
    from embryo import live_cavity as lc
    from embryo import pocket_body as pb
    settings, end, _ = plan(job, dt)
    model = pb.BodyCavity(lc.LiveCavityParams.lens(seed=job['seed'], dt=dt, end=end, **settings))
    try:
        return model.run(), model, None
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:]


def summarize(job, result, model, error, dt=DT):
    _, end, marks = plan(job, dt)
    snapshots = result['snapshots'] if result else model.snapshots
    cells = [dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'], water=s['water'])
             for s in snapshots if any(abs(s['t'] - m) < 1e-9 for m in marks)]
    history = [dict(t=s['t'], labels=s['labels']) for s in snapshots]
    out = dict(reached=snapshots[-1]['t'] if snapshots else None, planned_end=end, marks=marks, cells=cells, history=history,
               windows={l: list(window(l, dt)) for l in LITTERS},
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
    out = summarize(job, *simulate(job))
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), out['wall'], out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def observed():
    """Embryo-mean fractions per calibration litter, from the benchmark's prepared calibration files only."""
    for f, h in DATA_PINS.items():
        if sha256(DATA / f) != h:
            raise ValueError('benchmark calibration file changed: ' + f)
    embryos = json.loads((DATA / 'calibration_embryos.json').read_text())
    split = json.loads((DATA / 'split.json').read_text())
    records = [r for r in split['records'] if r['split'] == 'calibration']        # evaluation records are never used
    mean = lambda v: sum(v) / len(v)
    out = {}
    for litter, (regime, hours, _) in LITTERS.items():
        arms = {}
        for label, treatment in (('control', 'Control'), ('treated', 'PD03_1')):
            ids = [r['Embryo_ID'] for r in records if r['Experiment'] == litter and r['Treatment'] == treatment]
            if not ids or any(r['Regime'] != regime or r['exposure_hours'] != hours for r in records if r['Embryo_ID'] in ids):
                raise ValueError('litter metadata does not match the declared table: ' + litter)
            arms[label] = mean([embryos[i]['p_epi'] for i in ids])
            arms[label + '_embryos'] = len(ids)
        starts = [i for i in split['calibration_starting_embryos'] if i.startswith(litter + '_')]
        frac = lambda c, names: sum(c.get(k, 0) for k in names) / sum(c.values())
        arms['start_embryos'] = len(starts)
        arms['start_unassigned'] = mean([frac(embryos[i]['counts'], ('DP', 'DN')) for i in starts])
        arms['start_epi'] = mean([frac(embryos[i]['counts'], ('EPI',)) for i in starts])
        arms['effect'] = arms['treated'] - arms['control']
        out[litter] = arms
    return out


def baselines(obs):
    """Effect predictors the benchmark compares with, each made without the litter it predicts."""
    names = list(LITTERS)
    eff, hrs = {l: obs[l]['effect'] for l in names}, {l: LITTERS[l][1] for l in names}
    mean = lambda v: sum(v) / len(v)
    out = dict(zero={l: 0. for l in names}, others_mean={}, duration={})
    for l in names:
        rest = [m for m in names if m != l]
        out['others_mean'][l] = mean([eff[m] for m in rest])
        x, y = [hrs[m] for m in rest], [eff[m] for m in rest]
        mx, my = mean(x), mean(y)
        sxx = sum((a - mx)**2 for a in x)
        slope = sum((a - mx) * (b - my) for a, b in zip(x, y)) / sxx if sxx else 0.
        out['duration'][l] = max(-1., min(1., my + slope * (hrs[l] - mx)))
    return out


def mae(pred, obs):
    return sum(abs(pred[l] - obs[l]['effect']) for l in LITTERS) / len(LITTERS)


def complete(r):
    """Finished at its planned end with a clean solver, closed water ledger, consistent envelope, no body on the surface."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == r['planned_end'] and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.
            and all(at(r['cells'], m) is not None for m in r['marks']))


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def fractions(r, t, inner=False):
    """(NANOG-high, GATA6-high, undecided) fractions of the cells present at time t; optionally inner cells only."""
    snap = at(r['cells'], t)
    v = [x for x, i in zip(snap['labels'], snap['inner']) if i or not inner]
    if not v:
        return None
    return [v.count(1) / len(v), v.count(-1) / len(v), v.count(0) / len(v)]


def score(table, obs=None):
    obs = obs or observed()
    out, stats = dict.fromkeys(FORECASTS), dict(observed=obs)
    get = lambda arm, litter, s: table.get((arm, litter, s))
    mean = lambda v: sum(v) / len(v)
    stats['complete'] = sum(complete(v) for v in table.values())
    stats['incomplete'] = sorted('-'.join(str(x) for x in k if x is not None) for k, v in table.items() if not complete(v))
    stats['total'] = len(jobs())
    out['S1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    base = baselines(obs)
    stats['baseline_effect_mae'] = {k: mae(v, obs) for k, v in base.items()}
    stats['baseline_effects'] = base
    done = {a: all(complete(get(a, None, s)) for s in SEEDS) for a in CONTROLS}
    done.update({a: done[TREATED[a]['control']] and all(complete(get(a, l, s)) for l in LITTERS for s in SEEDS) for a in TREATED})
    pred = {}
    for arm, spec in TREATED.items():
        if not done[arm]:
            continue
        rows = {}
        for l in LITTERS:
            start, end = get(spec['control'], None, SEEDS[0])['windows'][l]
            c = [fractions(get(spec['control'], None, s), end)[0] for s in SEEDS]
            t = [fractions(get(arm, l, s), end)[0] for s in SEEDS]
            ci = [fractions(get(spec['control'], None, s), end, True) for s in SEEDS]
            ti = [fractions(get(arm, l, s), end, True) for s in SEEDS]
            rows[l] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t,
                           control_inner=mean([x[0] for x in ci if x]) if any(ci) else None,
                           treated_inner=mean([x[0] for x in ti if x]) if any(ti) else None,
                           control_error=mean(c) - obs[l]['control'], treated_error=mean(t) - obs[l]['treated'],
                           effect_error=mean(t) - mean(c) - obs[l]['effect'])
        pred[arm] = rows
        stats[f'effect_mae_{arm}'] = mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        stats[f'gate_{arm}'] = all(abs(rows[l][k]) <= MARGIN for l in LITTERS for k in ('control_error', 'treated_error', 'effect_error'))
    stats['predictions'] = pred
    if done['control']:
        stats['start'] = {l: dict(time=get('control', None, SEEDS[0])['windows'][l][0],
                                  by_history=[fractions(get('control', None, s), get('control', None, s)['windows'][l][0]) for s in SEEDS])
                          for l in LITTERS}
        und = {l: mean([x[2] for x in v['by_history']]) for l, v in stats['start'].items()}
        stats['start_undecided'] = und
        out['S13'] = all(und[l] >= .5 for l in LITTERS if LITTERS[l][0] == 'R5')
        out['S14'] = all(und[l] <= .10 for l in LITTERS if LITTERS[l][0] == 'R3')
    if 'block' in pred:
        p, m = pred['block'], stats['effect_mae_block']
        out['S2'] = all(p[l]['treated'] >= .95 for l in LITTERS)
        out['S3'] = m <= MARGIN
        out['S4'] = m < stats['baseline_effect_mae']['others_mean']
        out['S5'] = m < stats['baseline_effect_mae']['zero']
        out['S6'] = m < stats['baseline_effect_mae']['duration']
        out['S7'] = all(abs(p[l]['control_error']) <= MARGIN for l in LITTERS)
        out['S8'] = mean([abs(p[l]['control_error']) for l in LITTERS]) <= MARGIN
        by = lambda regime: mean([p[l]['effect'] for l in LITTERS if LITTERS[l][0] == regime])
        stats['stage_effect_block'] = dict(R5=by('R5'), R3=by('R3'))
        out['S9'] = abs(by('R5') - by('R3')) <= .05
    if 'half' in pred:
        out['S10'] = mean([pred['half'][l]['effect'] for l in LITTERS]) <= .10
    if 'block_slow' in pred:
        out['S11'] = any(pred['block_slow'][l]['treated'] < .95 for l in LITTERS)
        if 'block' in pred:
            out['S12'] = stats['effect_mae_block_slow'] < stats['effect_mae_block']
    if len(pred) == len(TREATED):
        out['S15'] = any(stats[f'gate_{a}'] for a in TREATED)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_saiz_coupled_calibration.py', ROOT / 'tests/test_signal_treatment.py',
             ROOT / 'tests/test_body_division.py', ROOT / 'benchmarks/stage_response/README.md',
             ROOT / 'benchmarks/stage_response/protocol.json', ROOT / 'reviews/2026-12-07-claude-saiz-coupled-verify.py',
             DATA / 'calibration_embryos.json', DATA / 'split.json']
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        windows={l: window(l) for l in LITTERS}, jobs=len(jobs()), pins=pins()), indent=1))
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
    order = sorted(jobs(), key=lambda j: -plan(j)[1])                  # longest first
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score(), indent=1))


def check_one(kind):
    arm, litter = kind
    job = dict(arm=arm, litter=litter, seed=1316)
    out = summarize(job, *simulate(job, dt=.5), dt=.5)
    out['job'] = job
    return kind, json.loads(json.dumps(out))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5 in every arm and litter, through summary and
    scoring.  Also confirms the benchmark's own baseline errors from the calibration files (data, not model
    outcomes).  Reports only whether each run finished; no model outcome printed."""
    begin = time.monotonic()
    obs = observed()
    b = {k: round(100 * mae(v, obs), 2) for k, v in baselines(obs).items()}
    assert b == dict(zero=36.90, others_mean=23.09, duration=13.78), b
    for l, (_, _, cells) in LITTERS.items():
        print(l, 'start, end:', window(l), 'observed control, treated: %.3f %.3f' % (obs[l]['control'], obs[l]['treated']))
    os.nice(19)
    kinds = sorted({(j['arm'], j['litter']) for j in jobs()}, key=str)
    with ProcessPoolExecutor(min(len(kinds), 11)) as pool:
        made = dict(pool.map(check_one, kinds))
    for kind, out in made.items():
        print(*kind, 'finished' if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    table = {key(j): dict(made[(j['arm'], j['litter'])], job=j) for j in jobs()}
    result = score(table, obs)
    assert all('error' not in v for v in made.values())
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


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
