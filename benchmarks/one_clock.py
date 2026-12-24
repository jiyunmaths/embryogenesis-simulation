"""One-clock study: the reference model with hydraulics on the same clock as divisions and genes.

Protocol: docs/one_clock_protocol.md.  The reference (embryo/reference_model.py) runs hydraulics at 400 s per model
unit while divisions and genes imply 5,760 s per unit, and switches the pump on at t = 18, after the fates settle.

    clock     time unit 5,760 s, nothing else changed                               control only
    limited   + water permeability / 8.6 (cavity growth near the embryo's 10 pL/h)   control only
    early     + pump on at t = 9.125, the 32-cell stage                              control, four calibration blocks, two late

The reference itself is not rerun: its controls are the base runs of control-split-v1 and its benchmark numbers those
of commitment-graded-v1 (w15).  GPU energy gradient (declared).  Commands: check, register, run, score.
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
BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
STUDY = 'one-clock-v1'
OUT = BENCH / STUDY
REF_CONTROL = BENCH / 'control-split-v1/runs'              # base-<seed>.json: reference controls (GPU, equal to the CPU runs)
REF_GRADED = BENCH / 'commitment-graded-v1/runs'           # w15-control-<seed>.json: reference labels at the window times
PROTOCOL = ROOT / 'docs/one_clock_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-one-clock-verify.py'
SEEDS, DT, FAR, END = rm.HISTORIES, rm.STEP, base.FAR, rm.END
LITTERS, STAGES, window = v1.LITTERS, v1.STAGES, v1.window
SECONDS, LIMIT, ONSET = 5760., 8.6, 9.125
VARIANTS = dict(clock=dict(time_unit_s=SECONDS), limited=dict(time_unit_s=SECONDS, membrane_lp_um_s_pa=.9e-6 / LIMIT),
                early=dict(time_unit_s=SECONDS, membrane_lp_um_s_pa=.9e-6 / LIMIT, activate=ONSET))
HOURS = SECONDS / 3600.                                     # hours per model unit on the one clock
CELLS64, PROBE = 16.625, (20., 28.)
W15_EFFECT_MAE, HOURS_BASELINE = .07216825043928854, .13778451231550554
FORECASTS = dict(K1=.75, K2=.80, K3=.70, K4=.70, K5=.85, K6=.70, K7=.70, K8=.60, K9=.70, K10=.55, K11=.60)


def jobs():
    out = [dict(variant=v, stage=None, seed=k) for v in VARIANTS for k in SEEDS]
    return out + [dict(variant='early', stage=s, seed=k) for s in STAGES for k in SEEDS]


def key(job):
    return job['variant'], job['stage'], job['seed']


def name(job):
    return f"{job['variant']}-{job['stage'] or 'control'}-{job['seed']}"


def plan(job, dt=DT):
    settings = dict(VARIANTS[job['variant']])
    if job['stage'] is None:
        marks = sorted({t for s in STAGES for t in window(s, dt)} | {END})
        return settings, END, marks
    start, end = window(job['stage'], dt)
    return {**settings, 'signal_treatment': ((start, FAR, 0., 0.),)}, end, [start, end]


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings, end, _ = plan(job, dt)
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt          # the coarse check keeps the onset on its grid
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
               history=[dict(t=s['t'], counts=[s['labels'].count(x) for x in (1, -1, 0)], water_pl=s['water'] * unit, share=s['share'])
                        for s in snapshots],
               windows={s: list(window(s, dt)) for s in STAGES}, body_log=model.body_log)
    if error:
        out['error'] = error
        return out
    events = result['lens_events']
    out.update(opened=[e['t'] for e in events if e['event'] == 'open'], ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def finished(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def clean(r):
    """As the earlier studies' completeness: clean solver, closed ledger, consistent envelope, no body on the surface."""
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return (not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9 and r['envelope_vol_error'] < 1e-9
            and r['surface_area_max'] == 0.)


def water(r, t):
    return next(h['water_pl'] for h in r['history'] if abs(h['t'] - t) < 1e-9)


def settled(r):
    """First time from which no cell is undecided."""
    h = r['history']
    return next((x['t'] for i, x in enumerate(h) if all(y['counts'][2] == 0 for y in h[i:])), None)


def labels(r, t):
    c = next(x for x in r['cells'] if abs(x['t'] - t) < 1e-9)
    return dict(zip(c['addresses'], c['labels']))


def reference():
    out = {}
    for k in SEEDS:
        control = json.loads((REF_CONTROL / f'base-{k}.json').read_text())
        graded = json.loads((REF_GRADED / f'w15-control-{k}.json').read_text())
        start = window('041114_R5')[0]
        early = next(c for c in graded['cells'] if abs(c['t'] - start) < 1e-9)['labels']
        out[k] = dict(end=labels(control, END), undecided_start=early.count(0) / len(early))
    return out


def score(table, ref=None, obs=None):
    ref = ref or reference()
    out, stats = dict.fromkeys(FORECASTS), {}
    mean = lambda x: sum(x) / len(x)
    high = lambda r, t: base.fractions(r, t)[0]
    done = {v: all(finished(table.get((v, None, k))) for k in SEEDS) for v in VARIANTS}
    blocks = all(finished(table.get(('early', s, k))) for s in STAGES for k in SEEDS)
    stats.update(done=done, blocks=blocks, total=len(jobs()), finished=sum(finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if finished(table.get(key(j))) and not clean(table[key(j)])))
    out['K1'] = stats['finished'] == len(jobs())
    control = lambda v: [table[v, None, k] for k in SEEDS]
    for v in VARIANTS:
        if done[v]:
            runs = control(v)
            stats[v] = dict(opened=[min(r['opened']) if r['opened'] else None for r in runs], settled=[settled(r) for r in runs],
                            water_64=[water(r, CELLS64) for r in runs], water_20=[water(r, 20.) for r in runs],
                            water_28=[water(r, 28.) for r in runs], water_end=[water(r, END) for r in runs],
                            share_end=[r['history'][-1]['share'] for r in runs], high_end=[sum(x == 1 for x in labels(r, END).values()) for r in runs],
                            same_as_reference=[labels(r, END) == ref[k]['end'] for r, k in zip(runs, SEEDS)],
                            reference_high=[sum(x == 1 for x in ref[k]['end'].values()) for k in SEEDS])
    if done['clock']:
        out['K2'] = sum(w >= 200. for w in stats['clock']['water_20']) >= 4
    if done['limited']:
        rate = [(b - a) / ((PROBE[1] - PROBE[0]) * HOURS) for a, b in zip(stats['limited']['water_20'], stats['limited']['water_28'])]
        stats['limited']['rate_pl_per_hour'] = rate
        out['K3'] = 6. <= mean(rate) <= 16.
        out['K8'] = sum(stats['limited']['same_as_reference']) >= 4
    if done['early']:
        e = stats['early']
        out['K4'] = sum(w >= 130. for w in e['water_64']) >= 4
        out['K5'] = all(o is not None and s is not None and o < s for o, s in zip(e['opened'], e['settled']))
        out['K6'] = sum(s is not None and s >= .95 for s in e['share_end']) >= 4
        out['K7'] = all(abs(a - b) <= 2 for a, b in zip(e['high_end'], e['reference_high']))
        start = table['early', None, SEEDS[0]]['windows']['041114_R5'][0]
        e['undecided_start'] = mean([base.fractions(r, start)[2] for r in control('early')])
        e['reference_undecided_start'] = mean([ref[k]['undecided_start'] for k in SEEDS])
        out['K11'] = abs(e['undecided_start'] - e['reference_undecided_start']) < .15
    if done['early'] and blocks:
        obs = obs or base.observed()
        rows = {}
        for stage in STAGES:
            end = table['early', None, SEEDS[0]]['windows'][stage][1]
            c = [high(table['early', None, k], end) for k in SEEDS]
            t = [high(table['early', stage, k], end) for k in SEEDS]
            rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t)
            if stage in LITTERS:
                rows[stage].update(control_error=mean(c) - obs[stage]['control'], treated_error=mean(t) - obs[stage]['treated'],
                                   effect_error=mean(t) - mean(c) - obs[stage]['effect'])
        stats['predictions'] = rows
        stats['effect_mae'] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        out['K9'] = stats['effect_mae'] < HOURS_BASELINE
        out['K10'] = stats['effect_mae'] <= W15_EFFECT_MAE + .03
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), Path(rm.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_one_clock_study.py', ROOT / 'tests/test_reference_model.py',
             ROOT / 'tests/fixtures/reference_model_1316.json', base.DATA / 'calibration_embryos.json', base.DATA / 'split.json',
             *[REF_CONTROL / f'base-{k}.json' for k in SEEDS], *[REF_GRADED / f'w15-control-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, variants=VARIANTS, reference=rm.SETTINGS,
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
    """Plumbing outside the registered grid: history 1316 at step 0.5, every variant and stage in full, on the GPU,
    through summary and scoring (its runs stand in for all five histories; marks moved onto the registered grid).
    No model outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = [j for j in jobs() if j['seed'] == SEEDS[0]]
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(j, seed=1316) for j in kinds]))
    for (v, s, _), out in made.items():
        print(v, s or 'control', 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['variant'], j['stage'], 1316]))
        for h in run['history']:                                     # the coarse grid stands in for the registered probe times
            if abs(h['t'] - 16.5) < 1e-9:
                run['history'].append(dict(h, t=CELLS64))
        table[key(j)] = run
    ref = {k: dict(end={}, undecided_start=.5) for k in SEEDS}
    result = score(table, ref=ref)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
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
