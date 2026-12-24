"""Inner-cell study: which tension difference keeps cells off the embryo surface while the cavity grows.

Protocol: docs/inner_cells_protocol.md.  In the archived runs the number of inner cells (cells with no face on the
embryo surface) falls as the cavity grows and reaches zero.  With equal cells the surface energy is lowest for a single
layer, because the areas of the embryo surface and of a round cavity are fixed and only the cell-cell area can change.
Three one-factor changes, each on two cavity clocks of pump-capacity-v1 (whose control runs are the base, not rerun):

    cohesion    contacts between two inner cells cost half                  body_inner_cohesion = 0.5
    face_low    cavity faces of outer cells cost half                       body_outer_face = 0.5
    face_high   cavity faces of outer cells cost double                     body_outer_face = 2.0

    early       pump on at t = 9.125 (32 cells)            supply       pump on at t = 18 (64 cells)

64 cells, controls only, GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import pump_capacity as pc
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'inner-cells-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'pump-capacity-v1'
PROTOCOL = ROOT / 'docs/inner_cells_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-10-claude-inner-cells-verify.py'
TEST = ROOT / 'tests/test_inner_cells_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS                                          # early, supply
ARMS = dict(cohesion=dict(body_inner_cohesion=.5), face_low=dict(body_outer_face=.5), face_high=dict(body_outer_face=2.))
MID = 28.125                                                  # a time at which the base runs kept their cells
MASS, KEPT, MANY = 8, 3, 10                                   # inner cells: a mass, some kept, the early-clock ceiling
FORECASTS = dict(I1=.55, I2=.45, I3=.55, I4=.70, I5=.60, I6=.50, I7=.70, I8=.65, I9=.55, I10=.80)


def jobs():
    return [dict(arm=a, clock=c, seed=k) for a in ARMS for c in CLOCKS for k in SEEDS]


def key(job):
    return job['arm'], job['clock'], job['seed']


def name(job):
    return f"{job['arm']}-{job['clock']}-{job['seed']}"


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings = {**CLOCKS[job['clock']], **ARMS[job['arm']]}
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=END, gradient_device=dev, **settings)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def largest(row):
    """Placement of the largest cavity body in one row of the body trace."""
    if not row['bodies']:
        return None
    b = max(row['bodies'], key=lambda x: x['water'])
    return {f: b[f] for f in ('depth', 'near_um', 'far_um', 'radius_um', 'inner_side_cos', 'inner_cells', 'outer_cells', 'roundness')}


def summarize(job, result, model, error, dev, marks=(MID, END)):
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    unit = model.p.water_pl() if callable(model.p.water_pl) else model.p.water_pl
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=END,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner']) for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], counts=[s['labels'].count(x) for x in (1, -1, 0)], inner=int(sum(s['inner'])),
                             cells=len(s['labels']), water_pl=s['water'] * unit, share=s['share']) for s in snapshots],
               cavity=[dict(t=r['t'], bodies=len(r['bodies']), **(largest(r) or {})) for r in model.body_trace],
               body_log=model.body_log, rejected_steps=getattr(model, 'rejected_steps', None))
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
def at(r, t):
    return next(c for c in r['cells'] if abs(c['t'] - t) < 1e-9)


def inner(r, t=END):
    return int(sum(at(r, t)['inner']))


def high(r, t=END):
    return at(r, t)['labels'].count(1)


def placed(r):
    """The largest body's placement at the end of a new run."""
    return next(c for c in reversed(r['cavity']) if abs(c['t'] - END) < 1e-9)


def one_sided(r):
    """An inner mass on one side: at least MASS inner cells, lying opposite an off-centre cavity."""
    c = placed(r)
    return bool(inner(r) >= MASS and c.get('inner_side_cos') is not None and c['inner_side_cos'] <= -.5 and c['depth'] >= .15)


def old_base():
    """The control runs of pump-capacity-v1: the same clocks with equal tensions."""
    return {(c, k): json.loads((OLD / 'runs' / f'{c}-control-{k}.json').read_text()) for c in CLOCKS for k in SEEDS}


def score(table, old=None):
    old = old or old_base()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {(a, c): all(oc.finished(table.get((a, c, k))) for k in SEEDS) for a in ARMS for c in CLOCKS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])),
                 base={c: dict(inner_mid=[inner(old[c, k], MID) for k in SEEDS], inner_end=[inner(old[c, k]) for k in SEEDS],
                               high_end=[high(old[c, k]) for k in SEEDS], water_end=[oc.water(old[c, k], END) for k in SEEDS]) for c in CLOCKS})
    out['I1'] = all(ok(table.get(key(j))) for j in jobs())
    for (a, c), full in done.items():
        if not full:
            continue
        runs = [table[a, c, k] for k in SEEDS]
        stats[f'{a}-{c}'] = dict(
            inner_mid=[inner(r, MID) for r in runs], inner_end=[inner(r) for r in runs], inner_peak=[max(h['inner'] for h in r['history']) for r in runs],
            high_end=[high(r) for r in runs], water_end=[oc.water(r, END) for r in runs], one_sided=[one_sided(r) for r in runs],
            depth_end=[placed(r)['depth'] for r in runs], side_cos_end=[placed(r).get('inner_side_cos') for r in runs],
            near_um=[placed(r)['near_um'] for r in runs], far_um=[placed(r)['far_um'] for r in runs],
            bodies_end=[placed(r)['bodies'] for r in runs], lining_inner_end=[placed(r)['inner_cells'] for r in runs],
            rejected_steps=[r.get('rejected_steps') for r in runs])
    many = lambda a, c, n: sum(x >= n for x in stats[f'{a}-{c}']['inner_end']) >= 4
    if done['cohesion', 'early']:
        out['I2'] = many('cohesion', 'early', KEPT)
    if done['cohesion', 'supply']:
        out['I3'] = many('cohesion', 'supply', MASS)
    if done['face_low', 'early'] and done['face_low', 'supply']:
        out['I4'] = sum(x <= b for c in CLOCKS for x, b in zip(stats[f'face_low-{c}']['inner_end'], stats['base'][c]['inner_end'])) >= 8
    if done['face_high', 'supply']:
        out['I5'] = many('face_high', 'supply', MASS)
    if done['face_high', 'early']:
        out['I6'] = many('face_high', 'early', KEPT)
    if all(done[a, 'early'] for a in ARMS):
        out['I7'] = all(x < MANY for a in ARMS for x in stats[f'{a}-early']['inner_end'])
    if all(done.values()):
        out['I8'] = not any(sum(stats[f'{a}-{c}']['one_sided']) >= 4 for a in ARMS for c in CLOCKS)
        pairs = [(stats[f'{a}-{c}'], stats['base'][c]) for a in ARMS for c in CLOCKS]
        out['I9'] = sum(abs(x - b) <= 3 for s, o in pairs for x, b in zip(s['high_end'], o['high_end'])) >= 24
        out['I10'] = all(abs(x - b) <= .02 * b for s, o in pairs for x, b in zip(s['water_end'], o['water_end']))
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(rm.__file__),
             ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'{c}-control-{k}.json' for c in CLOCKS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, reference=rm.SETTINGS,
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
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=(28., END))))


def cmd_check():
    """History 1316 at step 0.5, every arm on both clocks in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = [j for j in jobs() if j['seed'] == SEEDS[0]]
    with ProcessPoolExecutor(3) as pool:
        made = dict(pool.map(check_one, [dict(j, seed=1316) for j in kinds]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    table, old = {}, {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for c in run['cells']:
            if abs(c['t'] - 28.) < 1e-9:
                c['t'] = MID
        table[key(j)] = old[j['clock'], j['seed']] = run
    result = score(table, old=old)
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
