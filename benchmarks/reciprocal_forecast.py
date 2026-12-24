"""Reciprocal forecast: frozen predictions for two published experiments that were never used in fitting.

Protocol: docs/reciprocal_forecast_protocol.md.  Reference model with division to 128 cells, histories 1311-1315.

    add-<stage>   signal added (reading + 3) from the stage's window start to its end, six stages   (Saiz 2016 Fig. 2-3, FGF4)
    block-release block from 8 cells (t = 4.5) to 60 cells (t = 16), then untreated to t = 27.25      (Fig. 5, MEK inhibitor)
    add-release   signal added from t = 4.5 to 16, then untreated to t = 27.25                        (Fig. 5, FGF4)
    add-block     signal added from t = 4.5 to 16, then blocked to t = 27.25                          (Fig. 5g)
    control       untreated to t = 34.5

Nothing is scored against data here: the data for these experiments stay unopened.  GPU energy gradient (declared).

Commands: check, register, run, score.
"""

import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import commitment_memory as v1
from benchmarks import control_split as cs
from embryo import reference_model as rm

base = v1.base
ROOT = v1.ROOT
STUDY = 'reciprocal-forecast-v1'
BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/reciprocal_forecast_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-reciprocal-forecast-verify.py'
SEEDS, DT, FAR = rm.HISTORIES, rm.STEP, base.FAR
LITTERS, STAGES, window = v1.LITTERS, v1.STAGES, v1.window
CHANGE = dict(extra_division_rounds=1)
ADD = (1., 3.)                                               # (gain, offset): the size of the full commitment drive
ON, OFF, LATE = 4.5, 16., 27.25                              # 8 cells; 60 cells (30 h in embryos); 18 h later
SEQUENCES = {'block-release': ((ON, OFF, 0., 0.),), 'add-release': ((ON, OFF, *ADD),), 'add-block': ((ON, OFF, *ADD), (OFF, FAR, 0., 0.))}
ARMS = ['control', *('add-' + s for s in STAGES), *SEQUENCES]
END = rm.END
FORECASTS = dict(R1=.70, R2=.75, R3=.60, R4=.65, R5=.80, R6=.70, R7=.50)


def jobs():
    return [dict(arm=a, seed=k) for a in ARMS for k in SEEDS]


def key(job):
    return job['arm'], job['seed']


def name(job):
    return f"{job['arm']}-{job['seed']}"


def plan(job, dt=DT):
    """(settings, end, marks)."""
    arm = job['arm']
    grid = lambda t: t if t >= FAR else round(t / dt) * dt      # only the coarse check moves a time
    if arm == 'control':
        marks = sorted({t for s in STAGES for t in window(s, dt)} | {grid(OFF), grid(LATE)})
        return dict(CHANGE), marks[-1], marks
    if arm in SEQUENCES:
        windows = tuple((grid(a), grid(b), gain, offset) for a, b, gain, offset in SEQUENCES[arm])
        return {**CHANGE, 'signal_treatment': windows}, grid(LATE), [grid(OFF), grid(LATE)]
    start, end = window(arm[4:], dt)
    return {**CHANGE, 'signal_treatment': ((start, FAR, *ADD),)}, end, [start, end]


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings, end, _ = plan(job, dt)
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=end, gradient_device=dev, **settings)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, dt=DT):
    _, end, marks = plan(job, dt)
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    unit = model.p.water_pl() if callable(model.p.water_pl) else model.p.water_pl
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=end, marks=marks,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner']) for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], n=len(s['labels']), counts=[s['labels'].count(x) for x in (1, -1, 0)], inner=int(sum(s['inner'])),
                             water_pl=s['water'] * unit, share=s['share']) for s in snapshots],
               windows={s: list(window(s, dt)) for s in STAGES})
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], counts=last['counts']), opens=sum(e['event'] == 'open' for e in events),
               ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


def score(table):
    """Predictions: fractions (NANOG-high, GATA6-high, undecided) of all cells and of inner cells, mean over histories."""
    out, stats = dict.fromkeys(FORECASTS), {}
    mean = lambda x: sum(x) / len(x)
    stats['complete'] = sum(base.complete(r) for r in table.values())
    stats['incomplete'] = sorted(name(j) for j in jobs() if not base.complete(table.get(key(j))))
    out['R1'] = stats['complete'] == len(jobs())
    if not out['R1']:
        return dict(stats=stats, outcomes=out, brier=(FORECASTS['R1'] - 0.)**2, scored=1, held=0)

    def row(arm, t):
        runs = [table[arm, k] for k in SEEDS]
        whole = [base.fractions(r, t) for r in runs]
        inner = [base.fractions(r, t, inner=True) for r in runs]
        return dict(t=t, cells=[len(base.at(r['cells'], t)['labels']) for r in runs], by_history=whole,
                    all=[mean([w[i] for w in whole]) for i in range(3)],
                    inner=[mean([w[i] for w in inner if w]) for i in range(3)] if any(inner) else None,
                    water_pl=[next(h['water_pl'] for h in r['history'] if abs(h['t'] - t) < 1e-9) for r in runs])
    pred = {}
    for s in STAGES:
        start, end = table['control', SEEDS[0]]['windows'][s]
        c, a = row('control', end), row('add-' + s, end)
        pred['add-' + s] = dict(start=start, cells_at_start=[len(base.at(table['control', k]['cells'], start)['labels']) for k in SEEDS],
                                control=c, treated=a, effect=a['all'][0] - c['all'][0])
    for q in SEQUENCES:
        off, late = table[q, SEEDS[0]]['marks']
        pred[q] = dict(at_switch=row(q, off), at_end=row(q, late), control_at_switch=row('control', off), control_at_end=row('control', late))
    stats['predictions'] = pred
    high = lambda q, when, i=0: [w[i] for w in pred[q][when]['by_history']]
    out['R2'] = pred['add-041114_R5']['treated']['all'][0] <= .05
    out['R3'] = pred['add-late_R6']['effect'] <= -.30
    out['R4'] = sum(g >= .25 for g in high('block-release', 'at_end', 1)) >= 4
    out['R5'] = sum(n <= .05 for n in high('add-release', 'at_end')) >= 4
    out['R6'] = mean(high('add-block', 'at_end')) <= .10
    out['R7'] = pred['block-release']['at_end']['all'][0] - pred['block-release']['control_at_end']['all'][0] >= .10
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in out.items()) / len(out)
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(out), held=sum((FORECASTS[k] >= .5) == v for k, v in out.items()))


def pins():
    files = [Path(__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), Path(rm.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_reciprocal_forecast_study.py', ROOT / 'tests/test_extra_division.py',
             ROOT / 'tests/test_reference_model.py',]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, change=CHANGE, add=ADD, sequences=SEQUENCES, reference=rm.SETTINGS,
        windows={s: window(s) for s in STAGES}, jobs=len(jobs()), pins=pins()), indent=1))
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
    order = sorted(jobs(), key=lambda j: -plan(j)[1])
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), dt=.5)))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5, every arm in full on the GPU, through summary
    and scoring (its runs stand in for all histories).  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, seed=1316) for a in ARMS]))
    for (a, _), out in made.items():
        print(a, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    result = score({key(j): made[j['arm'], 1316] for j in jobs()})
    assert result['outcomes']['R1'] and all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
