"""Can this model hold an inner mass under a thin outer layer at the embryo's cavity volume, once the cells are put
there by hand? (placed-inner-mass-v1)

Protocol: docs/placed_inner_mass_protocol.md.  Every run is engulfment-threshold-v1's `lock` arm (the full-pump,
128-cell chassis with ICM-class cells unable to gain polarity) up to t = 25.75, the first step with at least 450 pL.
From there, in a subclass in this file (no model file is edited):

    pump off        the pump capacity is cut to zero, so the cavity volume stays fixed;
    tension         k (the apolar outside tension is 1 + k) is set to the arm's value;
    placement       the cells that are ICM-class at that step are moved towards the embryo centre while they have an
                    outside face (3% per move, up to 30 moves per step, as in sealed-outer-layer-v1), and no descent
                    step may enlarge their outside faces;
    release         at t = 26.75 the placement stops (except in `held`) and the model's own step takes over.

    arm      k after 25.75   released
    held     0.725           no
    r_k07    0.725           yes
    r_k15    1.5             yes
    r_k30    3.0             yes

GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import inner_cells as ic
from benchmarks import polar_inheritance as pi
from benchmarks import trophectoderm_layer as tl
from benchmarks import inner_retention_volume as irv
from benchmarks import early_clock_division as ecd
from benchmarks import engulfment_threshold as et
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import pocket_body as pb
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'placed-inner-mass-v1'
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/placed_inner_mass_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-13-claude-placed-inner-mass-verify.py'
TEST = ROOT / 'tests/test_placed_inner_mass_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCK, SETTINGS, CH, K0 = et.CLOCK, et.SETTINGS, et.CH, et.K0
T_PLACE, T_RELEASE = 25.75, 26.75
ARMS = dict(held=dict(k=K0, release=False), r_k07=dict(k=K0, release=True), r_k15=dict(k=1.5, release=True), r_k30=dict(k=3., release=True))
INNER = 1e-7                                                  # outside face at or below this: covered (as the model)
MOVES, SHRINK = 30, .97
ENERGY_KS = (K0, 1.5, 3.)                                     # the two geometries are compared under each of these
MARKS = tl.MARKS
COVERED, MIN_PLACED, KEEP, MASS, LABELS, WATER = .9, 8, .5, 16, 2, .005
FORECASTS = dict(P1=.40, P2=.50, P3=.40, P4=.75, P5=.35, P6=.55, P7=.45, P8=.65, P9=.70, P10=.45, P11=.70, P12=.80, P13=.45)


# ----------------------------------------------------------------------------- the model
class PlacedCavity(et.EngulfCavity):
    """engulfment-threshold-v1's lock arm, then a fixed cavity volume, a chosen k and a hand placement of the ICM-class
    cells under the outer layer, released or not."""

    def __init__(self, params, beta=0., inherit=False, k_after=K0, release=True, place_at=T_PLACE, release_at=T_RELEASE):
        if not place_at < release_at:
            raise ValueError('the placement must start before its release')
        super().__init__(params, beta=beta, inherit=inherit, k=K0, lock=True)
        self.k_after, self.release, self.place_at, self.release_at = float(k_after), bool(release), float(place_at), float(release_at)
        self.pump_off, self.placed, self.ref_tension, self.ref_pol, self.place_log = False, None, None, None, []
        self.nudges = self.nudge_fails = self.nudge_blocked = self.vetoes = self.grad_skips = 0

    # -- the pump: off from the placement on (the cavity volume is then fixed)
    def factor(self):
        return 0. if self.pump_off else super().factor()

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        self.pump_off = t >= self.place_at - 1e-9
        return super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)

    def wall_at(self, k, wall, n):
        """The outside tensions the model would use with this k and the polarity of the first placement step."""
        pol = self.ref_pol
        return np.r_[ref.WALL_CELL * (1. + .15 * pol) * (1. + k * (1. - pol)), np.asarray(wall, float)[n:]]

    def holding(self, t0):
        return t0 >= self.place_at - 1e-9 and (not self.release or t0 < self.release_at - 1e-9)

    def relax(self, model_relax, t0, t1, sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed=True):
        """The model's guarded descent step.  While the placement holds: first move exposed placed cells towards the
        centre, then take the descent step with no placed cell allowed a larger outside face."""
        n = n_cells
        if len(self.addr) != n:
            raise ValueError(('address list out of step with the cells', len(self.addr), n))
        placed = np.array([a in self.placed for a in self.addr], bool)
        if self.ref_tension is None:                                     # the contact tensions and polarity of the first placement step
            self.ref_tension, self.ref_pol = np.array(tensions, float), np.array(self.pol_trace[-1], float)
        same = self.ref_tension.shape == np.shape(tensions)
        row = dict(t=round(t1, 8), holding=bool(self.holding(t0)), placed=int(placed.sum()),
                   covered_before=int(np.sum(placed & (np.asarray(geom['walls'][:n]) <= INNER))),
                   energy=float(ref.interfacial_energy(geom, tensions, wall)),
                   energy_at={str(k): float(ref.interfacial_energy(geom, self.ref_tension, self.wall_at(k, wall, n))) for k in ENERGY_KS} if same else None,
                   nudges=0, fails=0, blocked=0, vetoes=0)
        self.place_log.append(row)
        if not row['holding']:
            return model_relax(sites, geom, shares, normals, offsets, tensions, wall, n_cells, step_dt, enclosed)
        sites = np.array(sites, float)
        for _ in range(MOVES):                                           # the hand placement
            out = np.flatnonzero(placed & (np.asarray(geom['walls'][:n]) > INNER))
            if not len(out):
                break
            sites[out] *= SHRINK
            new = ref.constrain_compartments(sites, shares, np.zeros(3), normals, offsets, geom['weights'], tol=1e-9)
            if new is None or (enclosed and np.any(new['walls'][n:] > 0.)):       # no fit, or a cavity pushed onto the surface
                sites[out] /= SHRINK
                row['fails' if new is None else 'blocked'] += 1
                break
            geom = new
            row['nudges'] += 1
        allowance = np.where(placed, np.maximum(np.asarray(geom['walls'][:n]), INNER), np.inf)
        e0 = ref.interfacial_energy(geom, tensions, wall)
        rejected, result = 0, (sites, geom)
        try:
            grad = ref.adjoint_site_gradient(sites, geom, normals, tensions, wall)
        except TypeError:                                                # a power cell vanished under the placement
            self.grad_skips += 1
            grad = None
        if grad is not None and float(np.sum(grad * grad)) != 0.:
            for k in range(16):                                          # the model's guarded descent, plus the hold
                candidate = sites - step_dt * (.5**k) * grad
                new = ref.constrain_compartments(candidate, shares, np.zeros(3), normals, offsets, geom['weights'], tol=1e-9)
                if new is None:
                    continue
                if enclosed and np.any(new['walls'][n:] > 0.):
                    rejected += 1
                    continue
                if np.any(new['walls'][:n] > allowance):
                    row['vetoes'] += 1
                    continue
                if ref.interfacial_energy(new, tensions, wall) <= e0 + 1e-12:
                    result = (candidate, new)
                    break
        self.nudges += row['nudges']; self.nudge_fails += row['fails']; self.nudge_blocked += row['blocked']; self.vetoes += row['vetoes']
        row['covered_after'] = int(np.sum(placed & (np.asarray(result[1]['walls'][:n]) <= INNER)))
        return result[0], result[1], rejected

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        t0 = self.snapshots[-1]['t'] if self.snapshots else 0.
        if t0 < self.place_at - 1e-9:
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        self.k = self.k_after
        if self.placed is None:                                          # the ICM-class cells at the placement step
            state = np.array([self.layer[a] for a in self.addr], float)
            self.placed = frozenset(a for a, c in zip(self.addr, tl.classes(state[:, 1], state[:, 2])) if c == -1)
        model_relax = pb.relax_enclosed
        pb.relax_enclosed = lambda *a, **kw: self.relax(model_relax, t0, t0 + dt, *a, **kw)
        try:
            return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)
        finally:
            pb.relax_enclosed = model_relax


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def on_step(t, dt):
    return t if dt == DT else round(t / dt) * dt


def build(job, dt=DT):
    arm = ARMS[job['arm']]
    settings = dict(SETTINGS, extra_division_rounds=1)
    if dt != DT:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    return PlacedCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=CH['beta'], inherit=CH['inherit'],
                        k_after=arm['k'], release=arm['release'], place_at=on_step(T_PLACE, dt), release_at=on_step(T_RELEASE, dt)), dev


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    model, dev = build(job, dt=dt)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = et.summarize(job, result, model, error, dev, marks=marks)
    out.update(k_after=model.k_after, release=model.release, place_at=model.place_at, release_at=model.release_at,
               placed=sorted(model.placed) if model.placed is not None else None, place_log=model.place_log, nudges=model.nudges,
               nudge_fails=model.nudge_fails, nudge_blocked=model.nudge_blocked, vetoes=model.vetoes, grad_skips=model.grad_skips)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
ok_run, at, labels = irv.ok_run, irv.at, irv.labels


def covered(r, t):
    """How many of the placed cells have no outside face at a saved step (None without the step or the placement)."""
    s = at(r['layer_steps'], t)
    if s is None or not r.get('placed'):
        return None
    flag = dict(zip(s['addresses'], s['inner']))
    return None if any(a not in flag for a in r['placed']) else sum(flag[a] == '1' for a in r['placed'])


def energy_change(r, k):
    """Relative change of the interfacial energy from the geometry at the start of the placement (the single layer)
    to the geometry at the release, both with the contact tensions and polarity of the first placement step and the
    outside tension of this k.  None without both rows."""
    log = r['place_log']
    a, b = (log[0] if log else None), at(log, r['release_at'] + r['step'])
    if a is None or b is None or a['energy_at'] is None or b['energy_at'] is None:
        return None
    return b['energy_at'][str(k)] / a['energy_at'][str(k)] - 1.


def readings(r):
    tp, tr = r['place_at'], r['release_at']
    n = len(r['placed']) if r.get('placed') else 0
    cr, ce = covered(r, tr), covered(r, END)
    wp, we = at(r['history'], tp), at(r['history'], END)
    sr, se = irv.shell_at(r, tr), irv.shell_at(r, END)
    return dict(placed=n, covered_place=covered(r, tp), covered_release=cr, covered_end=ce,
                kept=None if cr is None or ce is None or cr < MIN_PLACED else ce / cr,
                inner_release=at(r['history'], tr)['inner'], inner_end=we['inner'], water_place=wp['water_pl'], water_end=we['water_pl'],
                energy_change={str(k): energy_change(r, k) for k in ENERGY_KS}, thickness_release=sr['thickness_median_um'] if sr else None,
                thickness_end=se['thickness_median_um'] if se else None, side_cos_end=se['icm_side_cos'] if se else None,
                surface=r['surface_area_max'], nudges=r['nudges'], fails=r['nudge_fails'], blocked=r['nudge_blocked'], vetoes=r['vetoes'],
                rejected=r.get('rejected_steps'))


def label_changes(r, c):
    a, b = labels(r), labels(c)
    return None if set(a) != set(b) else sum(a[x] != b[x] for x in a)


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    K = lambda a, k: key(dict(arm=a, clock=CLOCK, seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok_run(table[key(j)])),
                 surface=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and table[key(j)]['surface_area_max'] > 0.))
    out['P1'] = all(ok_run(table.get(key(j))) for j in jobs())
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    for a in ARMS:
        if done[a]:
            stats[a] = [readings(table[K(a, k)]) for k in SEEDS]
    share = lambda s, where: None if not s['placed'] or s[where] is None else s[where] / s['placed']
    kept = lambda a: [s['kept'] for s in stats[a]]
    lower = lambda k: [None if s['energy_change'][str(k)] is None else s['energy_change'][str(k)] < 0. for s in stats['held']]
    if done['held']:
        s = stats['held']
        out['P2'] = four(s_['placed'] >= MIN_PLACED and share(s_, 'covered_release') >= COVERED for s_ in s)
        out['P3'] = four(s_['placed'] >= MIN_PLACED and share(s_, 'covered_end') >= COVERED for s_ in s)
        out['P8'] = four(x is True for x in lower(3.))
        out['P9'] = four(x is False for x in lower(K0))
        out['P10'] = four(x is True for x in lower(1.5))
    if done['r_k07']:
        out['P4'] = four(x is not None and x < KEEP for x in kept('r_k07'))
    if done['r_k15']:
        out['P5'] = four(x is not None and x >= KEEP for x in kept('r_k15'))
    if done['r_k30']:
        out['P6'] = four(x is not None and x >= KEEP for x in kept('r_k30'))
        out['P7'] = four(s_['covered_end'] is not None and s_['covered_end'] >= MASS for s_ in stats['r_k30'])
        if done['r_k07']:
            out['P11'] = four(None not in (x, y) and x > y for x, y in zip(kept('r_k30'), kept('r_k07')))
        if done['held']:
            changed = [label_changes(table[K('r_k30', k)], table[K('held', k)]) for k in SEEDS]
            stats['r_k30_label_changes'] = changed
            out['P12'] = all(c is not None and c <= LABELS for c in changed)
            out['P13'] = all(table[K(a, k)]['surface_area_max'] == 0. for a in ('held', 'r_k30') for k in SEEDS)
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), PROTOCOL, VERIFIER, TEST, Path(pb.__file__)]
    own = {str(p): base.sha256(p) for p in files}
    return {k: v for k, v in et.pins().items() if '/output/' not in k} | own


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clock=SETTINGS, arms=ARMS, chassis=CH,
        place_at=T_PLACE, release_at=T_RELEASE, moves=MOVES, shrink=SHRINK,
        thresholds=dict(covered=COVERED, min_placed=MIN_PLACED, keep=KEEP, mass=MASS, labels=LABELS, water=WATER),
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
    order = sorted(jobs(), key=lambda j: (j['seed'], list(ARMS).index(j['arm'])))
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


CHECK_MARKS = pi.CHECK_MARKS


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def check_table(made):
    """The build-check runs (history 1316, step 0.5) copied to the five histories.  Rows at the coarse marks are
    repeated at the study's marks, and the placement and release times are left as the check's own (26 and 27)."""
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['layer_history'], run['cavity'], run['shell'], run['layer_steps']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    return table


def cmd_check(workers=1, save=None):
    """History 1316 at step 0.5, every arm in full, through summary and scoring.  Only the mechanism's bookkeeping is
    asserted (the pump cut, the change of k, the placed set, when the placement acts); no outcome is printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] for v in made.values()), 'alignment'
    tp, tr = on_step(T_PLACE, .5), on_step(T_RELEASE, .5)
    for (a, c, _), v in made.items():
        arm = ARMS[a]
        assert v['place_at'] == tp and v['release_at'] == tr and v['release'] == arm['release'] and v['k_after'] == arm['k'] == v['k'], (a, 'settings')
        assert v['lock'] and v['rate'] == 1. and v['rounds'] == 1 and v['activate'] == 9. and at(v['history'], END)['cells'] == 128, (a, 'chassis')
        assert max(x['gain'] for x in v['lock_log']) <= 1e-12, (a, 'an ICM-class cell gained polarity under the lock')
        log = v['place_log']
        assert log and abs(log[0]['t'] - (tp + .5)) < 1e-9 and abs(log[-1]['t'] - END) < 1e-9, (a, 'placement records')
        assert all(abs(y['t'] - x['t'] - .5) < 1e-9 for x, y in zip(log, log[1:])), (a, 'a step without a placement record')
        assert all(x['holding'] == (not arm['release'] or x['t'] <= tr + 1e-9) for x in log), (a, 'when the placement holds')
        assert all(x['nudges'] == x['fails'] == x['blocked'] == x['vetoes'] == 0 for x in log if not x['holding']), (a, 'placement after release')
        assert all(x['energy_at'] is not None for x in log), (a, 'energy records')
        assert abs(log[0]['energy_at'][str(arm['k'])] / log[0]['energy'] - 1.) < 1e-9, (a, 'the outside tension is not the one the model used')
        s = at(v['layer_steps'], tp)
        assert v['placed'] == sorted(x for x, cl in zip(s['addresses'], s['cls']) if cl == 'I') and len(v['placed']) == log[0]['placed'], (a, 'placed set')
        water = [h['water_pl'] for h in v['history'] if h['t'] >= tp + .5 - 1e-9]
        assert max(water) - min(water) <= WATER * water[0] and at(v['history'], tp)['water_pl'] > 0., (a, 'the cavity volume moved after the pump cut')
    same = lambda a, b, t: all(x['addresses'] == y['addresses'] and x['inner'] == y['inner'] and x['cls'] == y['cls']
                               for x, y in zip(made[a, CLOCK, 1316]['layer_steps'], made[b, CLOCK, 1316]['layer_steps']) if x['t'] <= t + 1e-9)
    assert same('held', 'r_k07', tr) and same('held', 'r_k15', tp) and same('held', 'r_k30', tp), 'arms differ before they should'
    table = check_table(made)
    if save:
        Path(save).write_text(json.dumps({json.dumps(list(k)): v for k, v in table.items()}))
    result = score(table)
    missing = [k for k, v in result['outcomes'].items() if v is None]
    assert not missing, ('a forecast could not be scored', missing)
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')
    return made


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1); c.add_argument('--save', default=None)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers, args.save)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
