"""Oriented-division study: does a radial bias on the division axis at the 8-to-16 and 16-to-32 rounds make an inner
cell mass, and does it survive the cavity?

Protocol: docs/oriented_division_protocol.md.  polar-inheritance-v1 found that the model's long-axis divisions leave
both daughters on the surface, so only 3-4 inner cells exist at 32 cells.  Here the axis is biased towards the
embryo's radius.  The model takes the leading eigenvector of the cell's second-moment matrix C; this study gives it

    C / lambda_max + beta r r^T          (r the unit vector from the embryo centre to the cell's centroid)

for mothers of the fourth and fifth rounds (8 -> 16 and 16 -> 32 cells).  beta = 0 is the model; a large beta is a
radial division.  The change is made in a subclass in this file by handing the model's own split routine the biased
matrix (no model file is edited; beta = 0 reproduces the model exactly).

    arm            beta    inherit   k        clock
    none           0       no        0        early       (must equal the pump-capacity-v1 early controls)
    tilt03         0.3     no        0        early
    tilt1          1.0     no        0        early
    radial         1000    no        0        early and supply
    radial_polar   1000    yes       0.725    early and supply   (with the two changes of polar-inheritance-v1)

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
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm
from embryo import live_cavity as lc

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'oriented-division-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'pump-capacity-v1'
PROTOCOL = ROOT / 'docs/oriented_division_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-10-claude-oriented-division-verify.py'
TEST = ROOT / 'tests/test_oriented_division_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
ROUNDS = (3, 4)                                               # address length of the mother: 8 -> 16 and 16 -> 32 cells
RADIAL = 1000.
ARMS = dict(none=dict(beta=0., inherit=False, k=0.), tilt03=dict(beta=.3, inherit=False, k=0.), tilt1=dict(beta=1., inherit=False, k=0.),
            radial=dict(beta=RADIAL, inherit=False, k=0.), radial_polar=dict(beta=RADIAL, inherit=True, k=pi.K))
PAIRS = [(a, 'early') for a in ARMS] + [('radial', 'supply'), ('radial_polar', 'supply')]
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
MASS = 8
FORECASTS = dict(R1=.35, R2=.90, R3=.75, R4=.25, R5=.60, R6=.45, R7=.30, R8=.35, R9=.35, R10=.45, R11=.65, R12=.45, R13=.65, R14=.40)


def biased(cov, centre, beta):
    """The matrix whose leading eigenvector is the division axis, and the unit radius (None at the embryo centre)."""
    d = float(np.linalg.norm(centre))
    if beta == 0. or d < 1e-9:
        return cov, None
    r = np.asarray(centre, float) / d
    return cov / max(float(np.linalg.eigvalsh(cov)[-1]), 1e-18) + beta * np.outer(r, r), r


class OrientedCavity(pi.PolarCavity):
    """The live model with a radial bias on the division axis (and the two polarity changes of polar-inheritance-v1)."""

    def __init__(self, params, beta=0., inherit=False, k=0., rounds=ROUNDS):
        super().__init__(params, inherit=inherit, k=k)
        self.beta, self.rounds, self.axis_log = float(beta), tuple(rounds), []

    def divide(self, plan, addresses, batch, *rest):
        targets = {addresses.index(a): a for a in batch if len(a) in self.rounds}
        if self.beta == 0. or not targets:
            return super().divide(plan, addresses, batch, *rest)
        model_split, model_cell = lc.split, ref.fast_power_cell

        def cell(i, *args, **kwargs):
            out = model_cell(i, *args, **kwargs)
            if kwargs.get('compute_moments') and i in targets:
                cov, r = biased(out['cov'], out['vol_ctr'], self.beta)
                if r is not None:
                    was, now = np.linalg.eigh(out['cov'])[1][:, -1], np.linalg.eigh(cov)[1][:, -1]
                    self.axis_log.append(dict(mother=targets[i], model_cos=abs(float(was @ r)), cos=abs(float(now @ r))))
                    out = dict(out, cov=cov)
            return out

        def split(*args, **kwargs):                         # the model's own routine, reading the biased matrix
            ref.fast_power_cell = cell
            try:
                return model_split(*args, **kwargs)
            finally:
                ref.fast_power_cell = model_cell

        lc.split = split
        try:
            return super().divide(plan, addresses, batch, *rest)
        finally:
            lc.split = model_split


def jobs():
    return [dict(arm=a, clock=c, seed=k) for a, c in PAIRS for k in SEEDS]


key, name = ic.key, ic.name


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings = dict(CLOCKS[job['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = OrientedCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = pi.summarize(job, result, model, error, dev, marks=marks)
    out['axes'] = model.axis_log
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at, same_as, one_sided = ic.inner, ic.high, ic.at, pi.same_as, pi.one_sided


def inner_at_cells(r, n):
    """Inner cells at the last recorded step with n cells (None if no such step)."""
    rows = [h for h in r['history'] if h['cells'] == n]
    return rows[-1]['inner'] if rows else None


def inner_high(r):
    """NANOG-high cells among the inner cells at the end, and the inner count."""
    c = at(r, END)
    return [sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == 1), sum(1 for i in c['inner'] if i)]


def score(table, old=None):
    old = old or ic.old_base()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])))
    out['R1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        hist = lambda r, t, f: next(h[f] for h in r['history'] if abs(h['t'] - t) < 1e-9)
        mean = lambda xs: float(np.mean(xs)) if xs else None
        stats['-'.join(p)] = dict(
            cells_32=[hist(r, T32, 'cells') for r in runs], inner_16=[inner_at_cells(r, 16) for r in runs],
            **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
            inner_peak=[max(h['inner'] for h in r['history']) for r in runs], apolar_32=[hist(r, T32, 'apolar') for r in runs],
            apolar_outer_end=[hist(r, END, 'apolar_outer') for r in runs],
            biased_divisions=[len(r['axes']) for r in runs], model_cos=[mean([a['model_cos'] for a in r['axes']]) for r in runs],
            cos=[mean([a['cos'] for a in r['axes']]) for r in runs],
            unequal_divisions=[sum(d['share'] < .25 and len(d['mother']) in ROUNDS for d in r['divisions']) for r in runs],
            opened=[min(r['opened']) if r['opened'] else None for r in runs], high_end=[high(r) for r in runs],
            inner_high_end=[inner_high(r) for r in runs], water_end=[oc.water(r, END) for r in runs], one_sided=[one_sided(r) for r in runs],
            depth_end=[ic.placed(r).get('depth') for r in runs], side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            near_um=[ic.placed(r).get('near_um') for r in runs], far_um=[ic.placed(r).get('far_um') for r in runs],
            bodies_end=[ic.placed(r)['bodies'] for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs])
    S = lambda a, c='early': stats[f'{a}-{c}']
    many = lambda xs, n: sum(x >= n for x in xs) >= 4
    if done['none', 'early']:
        out['R2'] = all(same_as(table['none', 'early', k], old['early', k]) for k in SEEDS)
    if done['radial', 'early']:
        out['R3'] = many(S('radial')['inner_32'], MASS)
        out['R6'] = many(S('radial')['inner_64'], MASS)
        out['R7'] = many(S('radial')['inner_end'], MASS)
        out['R13'] = all(o is not None and o <= 12. for o in S('radial')['opened'])
        out['R14'] = many(S('radial')['inner_32'], 17)
    if done['tilt03', 'early']:
        out['R4'] = many(S('tilt03')['inner_32'], MASS)
    if done['tilt1', 'early']:
        out['R5'] = many(S('tilt1')['inner_32'], MASS)
    if done['radial_polar', 'early']:
        out['R8'] = many(S('radial_polar')['inner_end'], MASS)
    if done['radial', 'early'] and done['radial_polar', 'early']:
        out['R9'] = sum(a > b for a, b in zip(S('radial_polar')['inner_end'], S('radial')['inner_end'])) >= 4
    if done['radial', 'supply']:
        out['R10'] = many(S('radial', 'supply')['inner_end'], 12)
    if all(done.values()):
        out['R11'] = not any(sum(stats['-'.join(p)]['one_sided']) >= 4 for p in PAIRS)
    if done['none', 'early'] and done['radial', 'early']:
        out['R12'] = sum(abs(a - b) <= 3 for a, b in zip(S('radial')['high_end'], S('none')['high_end'])) >= 4
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(rm.__file__),
             Path(ref.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'early-control-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, pairs=PAIRS, rounds=ROUNDS,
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
    assert all((len(v['axes']) > 0) == (ARMS[a]['beta'] > 0.) for (a, c, _), v in made.items()), 'the bias was not applied as designed'
    table, old = {}, {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
        old.setdefault((j['clock'], j['seed']), run)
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
