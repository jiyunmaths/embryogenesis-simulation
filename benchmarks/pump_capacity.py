"""Pump-capacity study: the one-clock model with the measured permeability and a limit on ion supply.

Protocol: docs/pump_capacity_protocol.md.  one-clock-v1 slowed the cavity by dividing the membrane permeability by
8.6.  inflow-limit-v1 found that a fixed pump capacity (about 17 pL/h for the embryo) gives the same growth with the
measured permeability.  Here that limit runs in the live model (option ``pump_capacity_um3_s``):

    supply   time unit 5,760 s, measured permeability, capacity 4.813 um^3/s, pump on at t = 18      control only
    early    the same with the pump on at t = 9.125 (32 cells)                                       control, four calibration blocks

Compared with the `limited` and `early` arms of one-clock-v1 (not rerun).  64 cells, as in that study.  GPU energy
gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from embryo import reference_model as rm

base, v1, ROOT, BENCH = oc.base, oc.v1, oc.ROOT, oc.BENCH
STUDY = 'pump-capacity-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'one-clock-v1'
PROTOCOL = ROOT / 'docs/pump_capacity_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-10-claude-pump-capacity-verify.py'
SEEDS, DT, FAR, END, HOURS = oc.SEEDS, oc.DT, oc.FAR, oc.END, oc.HOURS
LITTERS, window = v1.LITTERS, v1.window
CAPACITY = 4.813                                              # um^3/s: 1.444e-15 osmol/s over 300 mOsm (inflow-limit-v1)
CAP_PL_H = CAPACITY * 3.6
SUPPLY = dict(time_unit_s=oc.SECONDS, pump_capacity_um3_s=CAPACITY)
VARIANTS = dict(supply=SUPPLY, early=dict(SUPPLY, activate=oc.ONSET))
CELLS64, PROBE = oc.CELLS64, oc.PROBE
OLD_EFFECT_MAE = .0924807504392885                            # one-clock-v1 early
FORECASTS = dict(P1=.70, P2=.75, P3=.70, P4=.65, P5=.60, P6=.75, P7=.60, P8=.80, P9=.35, P10=.40)


def jobs():
    out = [dict(variant=v, stage=None, seed=k) for v in VARIANTS for k in SEEDS]
    return out + [dict(variant='early', stage=s, seed=k) for s in LITTERS for k in SEEDS]


key, name = oc.key, oc.name


def plan(job, dt=DT):
    settings = dict(VARIANTS[job['variant']])
    if job['stage'] is None:
        marks = sorted({t for s in LITTERS for t in window(s, dt)} | {END})
        return settings, END, marks
    start, end = window(job['stage'], dt)
    return {**settings, 'signal_treatment': ((start, FAR, 0., 0.),)}, end, [start, end]


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings, end, _ = plan(job, dt)
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=end, gradient_device=dev, **settings)
    try:
        return model.run(), model, None, dev
    except Exception as error:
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
               windows={s: list(window(s, dt)) for s in LITTERS}, body_log=model.body_log)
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


def old_early():
    """End labels of the one-clock-v1 early controls."""
    return {k: oc.labels(json.loads((OLD / 'runs' / f'early-control-{k}.json').read_text()), END) for k in SEEDS}


def score(table, ref=None, obs=None, old=None):
    ref, old = ref or oc.reference(), old or old_early()
    out, stats = dict.fromkeys(FORECASTS), {}
    mean = lambda x: sum(x) / len(x)
    high = lambda r, t: base.fractions(r, t)[0]
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {v: all(oc.finished(table.get((v, None, k))) for k in SEEDS) for v in VARIANTS}
    blocks = all(oc.finished(table.get(('early', s, k))) for s in LITTERS for k in SEEDS)
    stats.update(done=done, blocks=blocks, total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])))
    out['P1'] = all(ok(table.get(key(j))) for j in jobs())
    for v in VARIANTS:
        if done[v]:
            runs = [table[v, None, k] for k in SEEDS]
            stats[v] = dict(opened=[min(r['opened']) if r['opened'] else None for r in runs], settled=[oc.settled(r) for r in runs],
                            water_64=[oc.water(r, CELLS64) for r in runs], water_20=[oc.water(r, 20.) for r in runs],
                            water_28=[oc.water(r, 28.) for r in runs], water_end=[oc.water(r, END) for r in runs],
                            share_end=[r['history'][-1]['share'] for r in runs],
                            high_end=[sum(x == 1 for x in oc.labels(r, END).values()) for r in runs],
                            same_as_reference=[oc.labels(r, END) == ref[k]['end'] for r, k in zip(runs, SEEDS)],
                            reference_high=[sum(x == 1 for x in ref[k]['end'].values()) for k in SEEDS])
            stats[v]['rate_pl_per_hour'] = [(b - a) / ((PROBE[1] - PROBE[0]) * HOURS) for a, b in zip(stats[v]['water_20'], stats[v]['water_28'])]
    if done['supply']:
        out['P2'] = 15. <= mean(stats['supply']['rate_pl_per_hour']) <= 18.
        out['P3'] = sum(stats['supply']['same_as_reference']) >= 4
    if done['early']:
        e = stats['early']
        out['P4'] = all(185. <= w <= 205. for w in e['water_64'])
        out['P5'] = all(640. <= w <= 700. for w in e['water_end'])
        out['P6'] = sum(s is not None and s >= .95 for s in e['share_end']) >= 4
        out['P8'] = all(o is not None and s is not None and o < s for o, s in zip(e['opened'], e['settled']))
        out['P9'] = all(abs(a - b) <= 2 for a, b in zip(e['high_end'], e['reference_high']))
        e['same_as_one_clock'] = [oc.labels(table['early', None, k], END) == old[k] for k in SEEDS]
        out['P10'] = sum(e['same_as_one_clock']) >= 3
    if done['early'] and blocks:
        obs = obs or base.observed()
        rows = {}
        for stage in LITTERS:
            end = table['early', None, SEEDS[0]]['windows'][stage][1]
            c = [high(table['early', None, k], end) for k in SEEDS]
            t = [high(table['early', stage, k], end) for k in SEEDS]
            rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), effect_error=mean(t) - mean(c) - obs[stage]['effect'])
        stats['predictions'] = rows
        stats['effect_mae'] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        out['P7'] = stats['effect_mae'] <= .11
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), Path(rm.__file__),
             ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, ROOT / 'tests/test_pump_capacity_study.py',
             ROOT / 'tests/test_pump_capacity.py', base.DATA / 'calibration_embryos.json', base.DATA / 'split.json',
             *[OLD / 'runs' / f'early-control-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, variants=VARIANTS, reference=rm.SETTINGS,
        jobs=len(jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    return {key(j): json.loads(p.read_text()) for j in jobs() for p in [OUT / 'runs' / f'{name(j)}.json'] if p.exists()}


def cmd_score():
    summary = score(load_table())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    if json.loads((OUT / 'registration.json').read_text())['pins'] != pins():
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
    """History 1316 at step 0.5, every variant and stage in full, on the GPU, through summary and scoring.  No outcome printed."""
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
        for h in run['history']:
            if abs(h['t'] - 16.5) < 1e-9:
                run['history'].append(dict(h, t=CELLS64))
        table[key(j)] = run
    result = score(table, ref={k: dict(end={}, undecided_start=.5) for k in SEEDS}, old={k: {} for k in SEEDS})
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    cmd_run(args.workers) if args.cmd == 'run' else dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()
