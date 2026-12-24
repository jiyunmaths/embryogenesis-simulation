"""Outer-layer thinning study: can outer cells take over the cavity lining from the sealed inner cells and leave a
one-sided inner mass?

Protocol: docs/outer_thinning_protocol.md.  The sealed runs already show that outer cells thin (the near wall is
2.3-7.4 um for 4.2 pL cells), so the question is whether outer cells wedge between the inner cells and the cavity.
Contractility (seal-contractility-v1, inner cavity face 1.70-2.55 against 1.55 for an outer wedge) moved nothing;
the seal's centre nudge, which moves any exposed sealed cell towards the embryo centre and so onto the cavity, is
the suspect.

Every arm: radial divisions (8->16, 16->32), unequal polarity inheritance, apolar surface tension k = 0.725 and the
seal of sealed-outer-layer-v1.  Changes:

    arm             f (body_outer_face)   nudge   m (apolar cavity-face contractility)
    spread          0.6                   yes     0
    free            1                     no      0
    spread_free     0.6                   no      0
    spread_free_c   0.6                   no      1

Robustness rule (all arms): when the energy gradient fails because a power cell vanishes under its perturbation,
the step makes no move and is counted.  Comparison (pinned, not rerun): sealed-outer-layer-v1 seal-early.  No model
file is edited.  64 cells, controls only, GPU energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import inner_cluster as icl
from benchmarks import sealed_outer_layer as sol
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'outer-thinning-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'sealed-outer-layer-v1'
PROTOCOL = ROOT / 'docs/outer_thinning_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-outer-thinning-verify.py'
TEST = ROOT / 'tests/test_outer_thinning_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
CLOCK = 'early'
F = .6
ARMS = dict(spread=dict(f=F, nudge=True, m=0.), free=dict(f=1., nudge=False, m=0.), spread_free=dict(f=F, nudge=False, m=0.),
            spread_free_c=dict(f=F, nudge=False, m=1.))
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
INNER = sol.INNER
MASS = 8
FORECASTS = dict(T1=.05, T2=.10, T3=.10, T4=.20, T5=.25, T6=.35, T7=.40, T8=.15, T9=.50, T10=.55, T11=.55, T12=.50, T13=.75)


class ThinningCavity(sol.SealedCavity):
    """The sealed arm of sealed-outer-layer-v1, with the centre nudge optional and apolar cavity-face contractility.
    Outer spreading is the model parameter body_outer_face, set in build()."""

    def __init__(self, params, nudge=True, m=0.):
        super().__init__(params, beta=od.RADIAL, c=0., seal=True)
        self.nudge, self.m = bool(nudge), float(m)
        self.contract_steps = self.grad_skips = self.exposed_sealed_steps = 0

    def relax(self, model_relax, pol, sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed=True):
        """SealedCavity.relax (c = 0, seal on) with the nudge optional, contractility, and the robustness rule."""
        n = n_cells
        if self.m:
            self.contract_steps += 1
            tensions = icl.state_tensions(tensions, pol, n, self.m, 0.)
        if len(self.addr) != n:
            raise ValueError(('address list out of step with the cells', len(self.addr), n))
        for i in np.flatnonzero(geom['walls'][:n] <= INNER):           # inner now: sealed from here on (a ratchet)
            self.sealed.add(self.addr[i])
        sealed = np.array([self.is_sealed(a) for a in self.addr], bool)
        if not sealed.any():
            return model_relax(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)
        self.seal_steps += 1
        self.exposed_sealed_steps += bool(np.any(sealed & (geom['walls'][:n] > INNER)))
        sites = np.array(sites, float)
        for _ in range(30 if self.nudge else 0):                         # move exposed sealed cells towards the centre
            out = np.flatnonzero(sealed & (geom['walls'][:n] > INNER))
            if not len(out):
                break
            sites[out] *= .97
            new = ref.constrain_compartments(sites, shares, np.zeros(3), normals, offsets, geom['weights'], tol=1e-9)
            if new is None:
                sites[out] /= .97
                break
            geom = new
            self.seal_nudges += 1
        allowance = np.where(sealed, np.maximum(geom['walls'][:n], INNER), np.inf)
        e0 = ref.interfacial_energy(geom, tensions, wall)
        try:
            grad = ref.adjoint_site_gradient(sites, geom, normals, tensions, wall)
        except TypeError:                                                # a power cell vanished under the perturbation
            self.grad_skips += 1
            return sites, geom, 0
        rejected, result = 0, (sites, geom)
        if float(np.sum(grad * grad)) != 0.:
            for k in range(16):                                          # the model's guarded descent, plus the seal
                candidate = sites - step_dt * (.5**k) * grad
                new = ref.constrain_compartments(candidate, shares, np.zeros(3), normals, offsets, geom['weights'], tol=1e-9)
                if new is None:
                    continue
                if enclosed and np.any(new['walls'][n:] > 0.):
                    rejected += 1
                    continue
                if np.any(new['walls'][:n] > allowance):
                    self.seal_rejects += 1
                    continue
                if ref.interfacial_energy(new, tensions, wall) <= e0 + 1e-12:
                    result = (candidate, new)
                    break
        breach = int(np.sum(sealed & (result[1]['walls'][:n] > INNER)))
        self.breach_steps += breach > 0
        self.breach_max = max(self.breach_max, breach)
        return result[0], result[1], rejected


def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=DT, dev=''):
    settings = dict(CLOCKS[job['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    arm = ARMS[job['arm']]
    if arm['f'] != 1.:
        settings['body_outer_face'] = arm['f']
    if dev:
        settings['gradient_device'] = dev
    return ThinningCavity(rm.params(job['seed'], dt=dt, end=END, **settings), nudge=arm['nudge'], m=arm['m'])


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    dev = cs.device()
    model = build(job, dt, dev)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = sol.summarize(job, result, model, error, dev, marks=marks)
    bodies = model.body_trace[-1]['bodies'] if model.body_trace else []
    big = max(bodies, key=lambda b: b['water']) if bodies else None
    out.update(contract_steps=model.contract_steps, grad_skips=model.grad_skips, exposed_sealed_steps=model.exposed_sealed_steps,
               nudge=model.nudge, outer_face=model.p.body_outer_face, inner_area_fraction_end=big and big.get('inner_area_fraction'))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, one_sided = ic.inner, ic.high, pi.one_sided
lining = sol.lining


def off(r):
    """Inner cells at the end that do not touch the largest cavity body."""
    return inner(r) - (lining(r) or 0)


def face_share(r):
    """Share of the largest cavity's faces that belong to inner cells at the end (by count)."""
    c = ic.placed(r)
    i, o = c.get('inner_cells') or 0, c.get('outer_cells') or 0
    return i / (i + o) if i + o else None


def old_runs():
    return {k: json.loads((OLD / 'runs' / f'seal-{CLOCK}-{k}.json').read_text()) for k in SEEDS}


def bound(flags, need=4):
    """flags: True/False per finished run, None per failed run.  The outcome whatever the failed runs would have shown,
    or None when they could decide it."""
    hits, miss = sum(f is True for f in flags), sum(f is None for f in flags)
    return True if hits >= need else (False if hits + miss < need else None)


def measure(runs):
    """Per-history measures; None for a failed run."""
    ok = lambda r, f: f(r) if oc.finished(r) else None
    return dict(
        **{f'inner_{n}': [ok(r, lambda r, t=t: inner(r, t)) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
        lining_end=[ok(r, lining) for r in runs], off_end=[ok(r, off) for r in runs], face_share_end=[ok(r, face_share) for r in runs],
        area_share_end=[ok(r, lambda r: r.get('inner_area_fraction_end')) for r in runs], high_end=[ok(r, high) for r in runs],
        water_end=[ok(r, lambda r: oc.water(r, END)) for r in runs], one_sided=[ok(r, one_sided) for r in runs],
        depth_end=[ok(r, lambda r: ic.placed(r).get('depth')) for r in runs], side_cos_end=[ok(r, lambda r: ic.placed(r).get('inner_side_cos')) for r in runs],
        near_um=[ok(r, lambda r: ic.placed(r).get('near_um')) for r in runs], far_um=[ok(r, lambda r: ic.placed(r).get('far_um')) for r in runs],
        **{f: [r.get(f) if r else None for r in runs] for f in ('reached', 'rejected_steps', 'seal_nudges', 'seal_rejects', 'breach_steps', 'breach_max',
                                                                 'sealed_end', 'contract_steps', 'grad_skips', 'exposed_sealed_steps')})


def score(table, old=None):
    old = old or old_runs()
    out, stats = dict.fromkeys(FORECASTS), {}
    runs = {a: [table.get((a, CLOCK, k)) for k in SEEDS] for a in ARMS}
    C = measure([old[k] for k in SEEDS])
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])), comparison=C)
    S = {a: measure(rs) for a, rs in runs.items()}
    stats.update(S)
    out['T1'] = all(oc.finished(table.get(key(j))) and oc.clean(table[key(j)]) for j in jobs())
    sided = {a: bound(S[a]['one_sided']) for a in ARMS}
    out['T2'], out['T3'], out['T4'], out['T5'] = sided['spread'], sided['free'], sided['spread_free'], sided['spread_free_c']
    out['T6'] = True if any(v is True for v in sided.values()) else (False if all(v is False for v in sided.values()) else None)
    pair = lambda a, f, test: bound([None if x is None else bool(test(x, y)) for x, y in zip(S[a][f], C[f])])
    out['T7'] = bound([None if x is None else x >= 3 for x in S['spread_free_c']['off_end']])
    out['T8'] = bound([None if x is None else x >= 3 for x in S['spread']['off_end']])
    out['T9'] = pair('free', 'inner_end', lambda x, y: x >= y - 2)
    out['T10'] = pair('spread', 'water_end', lambda x, y: x > y)
    out['T11'] = pair('spread', 'face_share_end', lambda x, y: x is not None and y is not None and x < y)
    out['T12'] = pair('spread_free_c', 'depth_end', lambda x, y: x > y)
    fates = [pair(a, 'high_end', lambda x, y: abs(x - y) <= 3) for a in ARMS]
    out['T13'] = True if all(v is True for v in fates) else (False if any(v is False for v in fates) else None)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(icl.__file__), Path(sol.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD / 'runs' / f'seal-{CLOCK}-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clock=CLOCK, clocks=CLOCKS, arms=ARMS,
        radial=od.RADIAL, inherit=True, k=pi.K, seal=True, rounds=od.ROUNDS, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), out in made.items():
        print(a, c, 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v and v['polarity_aligned'] for v in made.values())
    assert all(len(v['axes']) == 24 for v in made.values()), 'radial divisions'
    assert all(v['seal_steps'] > 0 for v in made.values()), 'the seal never acted'
    assert all(v['seal_nudges'] == 0 for (a, _, _), v in made.items() if not ARMS[a]['nudge']), 'a nudge in a no-nudge arm'
    print('gradient skips (solver counter):', {a: v['grad_skips'] for (a, _, _), v in made.items()})
    assert all((v['contract_steps'] > 0) == bool(ARMS[a]['m']) for (a, _, _), v in made.items()), 'contractility'
    assert all(v['outer_face'] == ARMS[a]['f'] for (a, _, _), v in made.items()), 'outer face factor'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    old = {k: table['spread', CLOCK, k] for k in SEEDS}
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
