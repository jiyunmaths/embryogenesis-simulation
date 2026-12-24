"""Division to 128 cells: qualification of the extra division round on the reference model.

Protocol: docs/division_128_protocol.md.  Reference model with `extra_division_rounds=1` (64 -> 128 cells between
t = 17 and 25), histories 1311-1315: a control to t = 34.5 and a complete block for the four Saiz calibration
litters and two later stages (frozen predictions only).  GPU energy gradient (declared).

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
STUDY = 'division-128-v1'
BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = BENCH / STUDY
REFERENCE = BENCH / 'commitment-graded-v1/runs'             # w15 controls: the reference model stopping at 64 cells
PROTOCOL = ROOT / 'docs/division_128_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-division-128-verify.py'
SEEDS, DT, FAR = rm.HISTORIES, rm.STEP, base.FAR
LITTERS, STAGES, window = v1.LITTERS, v1.STAGES, v1.window
LATE_PAIR = ('032514_R4', '051514_R3')
CHANGE = dict(extra_division_rounds=1)
T64, END = 16.625, rm.END
W15_MAE = .07216825043928854
FORECASTS = dict(D1=.70, D2=.85, D3=.75, D4=.80, D5=.75, D6=.65, D7=.70, D8=.70, D9=.60, D10=.40, D11=.65)


def jobs():
    return [dict(stage=s, seed=k) for s in (None, *STAGES) for k in SEEDS]


def key(job):
    return job['stage'], job['seed']


def name(job):
    return f"{job['stage'] or 'control'}-{job['seed']}"


def plan(job, dt=DT, t64=T64):
    if job['stage'] is None:
        marks = sorted({t for s in STAGES for t in window(s, dt)} | {t64})
        return dict(CHANGE), marks[-1], marks
    start, end = window(job['stage'], dt)
    return {**CHANGE, 'signal_treatment': ((start, FAR, 0., 0.),)}, end, [start, end]


def simulate(job, dt=DT, t64=T64):
    import torch
    torch.set_num_threads(1)
    settings, end, _ = plan(job, dt, t64)
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=end, gradient_device=dev, **settings)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, dt=DT, t64=T64):
    _, end, marks = plan(job, dt, t64)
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


def reference_labels(seed, t=T64):
    r = json.loads((REFERENCE / f'w15-control-{seed}.json').read_text())
    return next(h['labels'] for h in r['history'] if abs(h['t'] - t) < 1e-9)


def cells_at(run, t):
    return next(c for c in run['cells'] if abs(c['t'] - t) < 1e-9)


def score(table, obs=None, ref=None, t64=T64):
    obs = obs or base.observed()
    ref = ref or {k: reference_labels(k) for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), dict(observed=obs)
    mean = lambda x: sum(x) / len(x)
    high = lambda r, t: base.fractions(r, t)[0]
    stats['complete'] = sum(base.complete(r) for r in table.values())
    stats['incomplete'] = sorted(name(j) for j in jobs() if not base.complete(table.get(key(j))))
    out['D1'] = stats['complete'] == len(jobs())
    controls = [table.get((None, k)) for k in SEEDS]
    if all(base.complete(r) for r in controls):
        early = [cells_at(r, t64) for r in controls]
        last = [r['cells'][-1] for r in controls]
        end = [r['history'][-1] for r in controls]
        same = [e['labels'] == ref[k] for e, k in zip(early, SEEDS)]
        f64 = [e['labels'].count(1) / len(e['labels']) for e in early]
        fend = [l['labels'].count(1) / len(l['labels']) for l in last]
        kept = total = 0
        for e, l in zip(early, last):
            now = dict(zip(l['addresses'], l['labels']))
            for a, lab in zip(e['addresses'], e['labels']):
                if lab != 0:
                    total += 1
                    kept += all(v == lab for b, v in now.items() if b.startswith(a))
        stats['control'] = dict(same_at_64=same, cells_end=[len(l['labels']) for l in last], high_at_64=f64, high_end=fend,
                                undecided_end=[l['labels'].count(0) for l in last], lineages_kept=kept, lineages=total,
                                share_end=[h['share'] for h in end], water_end=[h['water_pl'] for h in end], inner_end=[h['inner'] for h in end])
        out['D2'] = all(same)
        out['D3'] = sum(abs(a - b) <= .05 for a, b in zip(f64, fend)) >= 4
        out['D4'] = all(l['labels'].count(0) == 0 and len(l['labels']) == 128 for l in last)
        out['D5'] = total > 0 and kept / total >= .95
        out['D6'] = sum(h['share'] is not None and h['share'] >= .95 for h in end) >= 4
        out['D7'] = sum(h['water_pl'] >= 100. for h in end) >= 4
        out['D8'] = sum(h['inner'] >= 28 for h in end) >= 4
    if out['D1']:
        rows = {}
        for stage in STAGES:
            start, end = table[None, SEEDS[0]]['windows'][stage]
            c = [high(table[None, k], end) for k in SEEDS]
            t = [high(table[stage, k], end) for k in SEEDS]
            rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t,
                               cells_at_start=[len(cells_at(table[None, k], start)['labels']) for k in SEEDS])
        stats['predictions'] = rows
        stats['effect_mae'] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        stats['reference_effect_mae'] = W15_MAE
        out['D9'] = stats['effect_mae'] < .1378
        out['D10'] = stats['effect_mae'] <= W15_MAE + .03
        out['D11'] = all(rows[l]['control'] + .05 <= rows[l]['treated'] <= .95 for l in LATE_PAIR)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), Path(rm.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_division_128_study.py', ROOT / 'tests/test_extra_division.py',
             ROOT / 'tests/test_reference_model.py', base.DATA / 'calibration_embryos.json', base.DATA / 'split.json',
             *(REFERENCE / f'w15-control-{k}.json' for k in SEEDS)]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, change=CHANGE, reference=rm.SETTINGS,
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
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5, t64=16.5), dt=.5, t64=16.5)))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5, control and every stage in full on the GPU,
    through summary and scoring (its runs stand in for all histories).  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(stage=s, seed=1316) for s in (None, *STAGES)]))
    for (s, _), out in made.items():
        print(s or 'control', 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    assert made[None, 1316]['history'][-1]['n'] == 128
    result = score({key(j): made[j['stage'], 1316] for j in jobs()}, ref={k: [] for k in SEEDS}, t64=16.5)
    assert result['outcomes']['D1'] and all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert all(len(reference_labels(k)) == 64 for k in SEEDS)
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
