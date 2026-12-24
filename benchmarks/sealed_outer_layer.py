"""Sealed-outer-layer study: if inner cells cannot reach the embryo surface once the cavity exists, does the inner mass
stay, sit on one side, and leave the cavity off-centre?

Protocol: docs/sealed_outer_layer_protocol.md.  inner-mass-retention-v1 and inner-cluster-v1: every inner cell lost
during the first cavity expansion left by gaining a face on the embryo surface; no tension rule stopped it.  An
exploratory trace (reviews/2026-12-11-claude-cavity-centring-trace.md) showed that the cavity is centred by the
tension balance, not by the model's guard that keeps the cavity off the surface.

The seal: once a cavity body exists, a cell that is inner (no surface face) is sealed, and so are its descendants.
In each relaxation step a sealed cell found on the surface is moved towards the centre (x 0.97, at most 30 times, as
the model does for cavity bodies), and a descent candidate that gives a sealed cell a surface face is rejected (as the
model rejects a body on the surface).  Outer cells may still become inner (and are then sealed).

    arm         divisions   inherit, k     cohesion c   seal   clock
    seal        radial      yes, 0.725     0            yes    early and supply
    seal_coh    radial      yes, 0.725     0.5          yes    early
    seal_plain  model       yes, 0.725     0            yes    early

Comparison runs (pinned, not rerun): inner-cluster-v1 base-early (radial_polar without seal; equal to
oriented-division-v1 radial_polar-early) and oriented-division-v1 radial_polar-supply.  No model file is edited: the
seal is applied in a subclass by wrapping pocket_body.relax_enclosed for the step.  64 cells, controls only, GPU
energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm
from embryo import pocket_body as pb

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'sealed-outer-layer-v1'
OUT = BENCH / STUDY
OLD_EARLY, OLD_SUPPLY = BENCH / 'inner-cluster-v1', BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/sealed_outer_layer_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-11-claude-sealed-outer-layer-verify.py'
TEST = ROOT / 'tests/test_sealed_outer_layer_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
INNER = 1e-7                                                  # surface face at or below this: inner (as the model)
ARMS = dict(seal=dict(beta=od.RADIAL, c=0.), seal_coh=dict(beta=od.RADIAL, c=.5), seal_plain=dict(beta=0., c=0.))
PAIRS = [('seal', 'early'), ('seal_coh', 'early'), ('seal_plain', 'early'), ('seal', 'supply')]
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
MASS = 8
FORECASTS = dict(S1=.30, S2=.80, S3=.35, S4=.30, S5=.35, S6=.30, S7=.70, S8=.65, S9=.55, S10=.30, S11=.55, S12=.40, S13=.45)


class SealedCavity(od.OrientedCavity):
    """Radial (or model) divisions, unequal polarity inheritance, apolar surface tension, optional apolar cohesion,
    and the seal."""

    def __init__(self, params, beta=od.RADIAL, c=0., seal=True):
        super().__init__(params, beta=beta, inherit=True, k=pi.K)
        self.c, self.seal = float(c), bool(seal)
        self.addr, self.sealed = [''], set()
        self.seal_steps = self.seal_nudges = self.seal_rejects = self.breach_steps = self.breach_max = self.cohesion_steps = 0

    def divide(self, plan, addresses, batch, *rest):
        out = super().divide(plan, addresses, batch, *rest)
        self.addr = list(out[0])
        return out

    def is_sealed(self, a):
        return any(a.startswith(s) for s in self.sealed)

    def relax(self, model_relax, pol, sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed=True):
        n = n_cells
        if self.c:
            self.cohesion_steps += 1
            tensions = icl.state_tensions(tensions, pol, n, 0., self.c)
        if not self.seal:
            return model_relax(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)
        if len(self.addr) != n:
            raise ValueError(('address list out of step with the cells', len(self.addr), n))
        for i in np.flatnonzero(geom['walls'][:n] <= INNER):           # inner now: sealed from here on (a ratchet)
            self.sealed.add(self.addr[i])
        sealed = np.array([self.is_sealed(a) for a in self.addr], bool)
        if not sealed.any():
            return model_relax(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)
        self.seal_steps += 1
        sites = np.array(sites, float)
        for _ in range(30):                                              # move exposed sealed cells towards the centre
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
        grad = ref.adjoint_site_gradient(sites, geom, normals, tensions, wall)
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

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        if not self.nb or not (self.seal or self.c):
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        model_relax = pb.relax_enclosed
        pb.relax_enclosed = lambda *a, **kw: self.relax(model_relax, pol, *a, **kw)
        try:
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        finally:
            pb.relax_enclosed = model_relax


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
    model = SealedCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), **ARMS[job['arm']])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = od.summarize(job, result, model, error, dev, marks=marks)
    out.update(seal_steps=model.seal_steps, seal_nudges=model.seal_nudges, seal_rejects=model.seal_rejects, breach_steps=model.breach_steps,
               breach_max=model.breach_max, cohesion_steps=model.cohesion_steps, sealed_end=sum(model.is_sealed(a) for a in model.addr))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
inner, high, at, one_sided, inner_high = ic.inner, ic.high, ic.at, pi.one_sided, od.inner_high


def lining(r):
    """Inner cells touching the largest cavity body at the end."""
    return ic.placed(r).get('inner_cells')


def mixed(r):
    """The inner cells at the end include a NANOG-high and a GATA6-high cell."""
    c = at(r, END)
    labels = [x for i, x in zip(c['inner'], c['labels']) if i]
    return 1 in labels and -1 in labels


def old_runs():
    early = {k: json.loads((OLD_EARLY / 'runs' / f'base-early-{k}.json').read_text()) for k in SEEDS}
    supply = {k: json.loads((OLD_SUPPLY / 'runs' / f'radial_polar-supply-{k}.json').read_text()) for k in SEEDS}
    return dict(early=early, supply=supply)


def score(table, old=None):
    old = old or old_runs()
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r)
    done = {p: all(oc.finished(table.get((*p, k))) for k in SEEDS) for p in PAIRS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not oc.clean(table[key(j)])),
                 comparison={c: dict(inner_end=[inner(old[c][k]) for k in SEEDS], high_end=[high(old[c][k]) for k in SEEDS],
                                     water_end=[oc.water(old[c][k], END) for k in SEEDS], depth_end=[ic.placed(old[c][k]).get('depth') for k in SEEDS])
                             for c in old})
    out['S1'] = all(ok(table.get(key(j))) for j in jobs())
    for p, full in done.items():
        if not full:
            continue
        runs = [table[(*p, k)] for k in SEEDS]
        stats['-'.join(p)] = dict(
            **{f'inner_{n}': [inner(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
            inner_peak=[max(h['inner'] for h in r['history']) for r in runs], lining_end=[lining(r) for r in runs],
            opened=[min(r['opened']) if r['opened'] else None for r in runs], high_end=[high(r) for r in runs],
            inner_high_end=[inner_high(r) for r in runs], mixed_end=[mixed(r) for r in runs], water_end=[oc.water(r, END) for r in runs],
            one_sided=[one_sided(r) for r in runs], depth_end=[ic.placed(r).get('depth') for r in runs],
            side_cos_end=[ic.placed(r).get('inner_side_cos') for r in runs],
            near_um=[ic.placed(r).get('near_um') for r in runs], far_um=[ic.placed(r).get('far_um') for r in runs],
            bodies_end=[ic.placed(r)['bodies'] for r in runs], rejected_steps=[r.get('rejected_steps') for r in runs],
            **{f: [r.get(f) for r in runs] for f in ('seal_steps', 'seal_nudges', 'seal_rejects', 'breach_steps', 'breach_max', 'sealed_end')})
    S = lambda a, c='early': stats[f'{a}-{c}']
    C = stats['comparison']
    many = lambda xs, n: sum(x is not None and x >= n for x in xs) >= 4
    count = lambda xs: sum(bool(x) for x in xs) >= 4
    if done['seal', 'early']:
        s = S('seal')
        out['S2'] = many(s['inner_end'], MASS)
        out['S3'] = many(s['depth_end'], .15)
        out['S4'] = count(s['one_sided'])
        out['S7'] = sum(x is not None and x <= -.5 for x in s['side_cos_end']) >= 4
        out['S8'] = sum(abs(a - b) <= .1 * b for a, b in zip(s['water_end'], C['early']['water_end'])) >= 4
        out['S9'] = sum(abs(a - b) <= 3 for a, b in zip(s['high_end'], C['early']['high_end'])) >= 4
        out['S11'] = count(s['mixed_end'])
        out['S12'] = sum(n - (l or 0) >= 3 for n, l in zip(s['inner_end'], s['lining_end'])) >= 4
    if done['seal_coh', 'early']:
        out['S5'] = count(S('seal_coh')['one_sided'])
    if done['seal', 'supply']:
        out['S6'] = count(S('seal', 'supply')['one_sided'])
    if done['seal_plain', 'early']:
        out['S10'] = many(S('seal_plain')['inner_end'], MASS)
    if all(done.values()):
        out['S13'] = any(count(stats['-'.join(p)]['one_sided']) for p in PAIRS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(icl.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', PROTOCOL, VERIFIER, TEST,
             *[OLD_EARLY / 'runs' / f'base-early-{k}.json' for k in SEEDS], *[OLD_SUPPLY / 'runs' / f'radial_polar-supply-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, inherit=True, k=pi.K,
        pairs=PAIRS, rounds=od.ROUNDS, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    assert all(len(v['axes']) == (24 if ARMS[a]['beta'] else 0) for (a, c, _), v in made.items()), 'division rule'
    assert all(v['seal_steps'] > 0 for v in made.values()), 'the seal never acted'
    assert all((v['cohesion_steps'] > 0) == bool(ARMS[a]['c']) for (a, c, _), v in made.items()), 'cohesion'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    old = {c: {k: table['seal', c, k] for k in SEEDS} for c in CLOCKS}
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
