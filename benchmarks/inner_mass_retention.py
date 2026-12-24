"""Inner-mass retention study: with radial divisions supplying an inner cell mass at 32 cells, which tension
difference keeps it while the cavity grows?

Protocol: docs/inner_mass_retention_protocol.md.  oriented-division-v1 made 10-13 inner cells at 32 cells and lost
them all to the cavity.  inner-cells-v1 found that a higher cavity-face tension of outer cells kept inner cells on the
late clock but had none to keep on the early one.  Here every arm has radial divisions at the 8-to-16 and 16-to-32
rounds (benchmarks/oriented_division.py, beta = 1000, no polarity change) plus one of the model's own options:

    arm              body_outer_face   body_inner_cohesion   clock
    radial           1                 1                     early    (must equal oriented-division-v1 radial-early)
    face15           1.5               1                     early
    face2            2                 1                     early and supply
    cohesion         1                 0.5                   early
    face2_cohesion   2                 0.5                   early

64 cells, controls only, GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import pump_capacity as pc
from benchmarks import inner_cells as ic
from benchmarks import polar_inheritance as pi
from benchmarks import oriented_division as od
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'inner-mass-retention-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/inner_mass_retention_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-inner-mass-retention-verify.py'
TEST = ROOT / 'tests/test_inner_mass_retention_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
RADIAL = dict(beta=od.RADIAL, inherit=False, k=0.)
ARMS = dict(radial={}, face15=dict(body_outer_face=1.5), face2=dict(body_outer_face=2.), cohesion=dict(body_inner_cohesion=.5),
            face2_cohesion=dict(body_outer_face=2., body_inner_cohesion=.5))
PAIRS = [(a, 'early') for a in ARMS] + [('face2', 'supply')]
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
MASS = 8
FORECASTS = dict(S1=.30, S2=.85, S3=.55, S4=.45, S5=.25, S6=.25, S7=.50, S8=.35, S9=.65, S10=.60, S11=.70, S12=.40)


def jobs():
    return [dict(arm=a, clock=c, seed=k) for a, c in PAIRS for k in SEEDS]


key, name = ic.key, ic.name


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings = {**CLOCKS[job['clock']], **ARMS[job['arm']]}
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = od.OrientedCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **RADIAL)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


summarize = od.summarize


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at, same_as, one_sided, inner_high = ic.inner, ic.high, ic.at, pi.same_as, pi.one_sided, od.inner_high


def old_radial():
    return {k: json.loads((OLD / 'runs' / f'radial-early-{k}.json').read_text()) for k in SEEDS}


def score(table, old=None):
    old = old or old_radial()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])))
    out['S1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        stats['-'.join(p)] = dict(
            **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
            inner_peak=[max(h['inner'] for h in r['history']) for r in runs],
            opened=[min(r['opened']) if r['opened'] else None for r in runs], high_end=[high(r) for r in runs],
            inner_high_end=[inner_high(r) for r in runs], water_end=[oc.water(r, END) for r in runs], one_sided=[one_sided(r) for r in runs],
            depth_end=[ic.placed(r).get('depth') for r in runs], side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            near_um=[ic.placed(r).get('near_um') for r in runs], far_um=[ic.placed(r).get('far_um') for r in runs],
            bodies_end=[ic.placed(r)['bodies'] for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs])
    S = lambda a, c='early': stats[f'{a}-{c}']
    many = lambda xs, n: sum(x >= n for x in xs) >= 4
    if done['radial', 'early']:
        out['S2'] = all(same_as(table['radial', 'early', k], old[k]) for k in SEEDS)
    if done['face2', 'early']:
        out['S3'] = many(S('face2')['inner_64'], MASS)
        out['S4'] = many(S('face2')['inner_end'], MASS)
    if done['face15', 'early']:
        out['S5'] = many(S('face15')['inner_end'], MASS)
    if done['cohesion', 'early']:
        out['S6'] = many(S('cohesion')['inner_end'], MASS)
    if done['face2_cohesion', 'early']:
        out['S7'] = many(S('face2_cohesion')['inner_end'], MASS)
    if done['face2_cohesion', 'early'] and done['face2', 'early']:
        out['S8'] = sum(a > b for a, b in zip(S('face2_cohesion')['inner_end'], S('face2')['inner_end'])) >= 4
    if done['face2', 'supply']:
        out['S9'] = many(S('face2', 'supply')['inner_end'], 12)
    if all(done.values()):
        out['S10'] = not any(sum(stats['-'.join(p)]['one_sided']) >= 4 for p in PAIRS)
    if done['radial', 'early'] and done['face2', 'early']:
        out['S11'] = sum(abs(a - b) <= 3 for a, b in zip(S('face2')['high_end'], S('radial')['high_end'])) >= 4
        out['S12'] = sum(a >= .9 * b for a, b in zip(S('face2')['water_end'], S('radial')['water_end'])) >= 4
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'radial-early-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, radial=RADIAL, pairs=PAIRS, rounds=od.ROUNDS,
        reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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


CHECK_MARKS = pi.CHECK_MARKS


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def cmd_check():
    """History 1316 at step 0.5, every arm-clock pair in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=c, seed=1316) for a, c in PAIRS]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v and v['polarity_aligned'] for v in made.values())
    assert all(len(v['axes']) == 24 for v in made.values()), 'the radial bias was not applied as designed'
    table, old = {}, {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
        old.setdefault(j['seed'], run)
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
