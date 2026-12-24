"""Does an inner mass survive the embryo's fill rate when apolar cells pull hard enough on the outside surface to be
engulfed, and when ICM-class cells cannot regain polarity? (engulfment-threshold-v1)

Protocol: docs/engulfment_threshold_protocol.md.  The chassis is early-clock-division-v1's `early128` arm: radial
8->16 and 16->32 rounds, unequal polarity inheritance, the passive stage-1 TE/ICM layer, pump on at 32 cells at the
full rate, one extra division round (128 cells).  Its five archived runs are the control.

Two changes, both in a subclass in this file (no model file is edited; both off is the control's class):

    k       the outside-surface tension of a cell is (1 + 0.15 pol)(1 + k (1 - pol)), as in polar-inheritance-v1.
            A flat tissue engulfs an apolar cell only if its outside tension exceeds a polarised cell's (1.15) plus
            the cell-cell tension (0.70): k > 0.85.  The chassis has k = 0.725, just below.
    lock    a cell whose TE/ICM class is ICM cannot gain polarity (it can still lose it).  Class follows polarity
            with a lag, so the lock closes a loop: ICM-class cells that reach the outside stay apolar.

    arm        k       lock
    k10        1.0     no
    k15        1.5     no
    lock       0.725   yes
    lock_k10   1.0     yes
    lock_k15   1.5     yes

GPU energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import trophectoderm_layer as tl
from benchmarks import inner_retention_volume as irv
from benchmarks import early_clock_division as ecd
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from benchmarks import blastocyst_moving_lumen_icm as icm_ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'engulfment-threshold-v1'
OUT, CONTROL = BENCH / STUDY, BENCH / 'early-clock-division-v1'
PROTOCOL = ROOT / 'docs/engulfment_threshold_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-13-claude-engulfment-threshold-verify.py'
TEST = ROOT / 'tests/test_engulfment_threshold_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCK, SETTINGS, CH = ecd.CLOCK, ecd.SETTINGS, ecd.CH
K0 = pi.K                                                    # 0.725: the chassis
K_THRESHOLD = 1.15 * icm_ref.WALL_CELL + icm_ref.GAMMA_CC0 - 1.     # 0.85: outside tension of an apolar cell = polarised + cell-cell
ARMS = dict(k10=dict(k=1.), k15=dict(k=1.5), lock=dict(k=K0, lock=True), lock_k10=dict(k=1., lock=True), lock_k15=dict(k=1.5, lock=True))
MARKS, T32 = tl.MARKS, tl.T32
MASS64, MASS128, MASS_END, OUTSIDE, SIDE, WATER, LABELS = 12, 16, 12, 5, -.5, .95, 8
FORECASTS = dict(E1=.50, E2=.25, E3=.15, E4=.25, E5=.12, E6=.12, E7=.35, E8=.50, E9=.40, E10=.30, E11=.65, E12=.60, E13=.80,
                 E14=.60, E15=.30, E16=.30)


# ----------------------------------------------------------------------------- the model
class EngulfCavity(ecd.DivisionCavity):
    """The control's chassis with a choice of k and, optionally, no polarity gain for ICM-class cells."""

    def __init__(self, params, beta=0., inherit=False, k=0., lock=False):
        super().__init__(params, beta=beta, inherit=inherit, k=k)
        self.lock, self.pol_cap, self.lock_log = bool(lock), {}, []

    def divide(self, plan, addresses, batch, *rest):
        out = super().divide(plan, addresses, batch, *rest)
        self.pol_cap = {a: float(p) for a, p in zip(out[0], out[5])}        # polarity after the division, before the next step
        return out

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        t0 = self.snapshots[-1]['t'] if self.snapshots else 0.
        n = len(pol)
        state = np.array([self.layer[a] for a in self.addr], float)
        icm = tl.classes(state[:, 1], state[:, 2]) == -1                # the class at the start of the step
        cap = np.array([self.pol_cap.get(a, np.inf) for a in self.addr], float)
        known = np.isfinite(cap)
        excess = float(np.max((pol - cap)[icm & known], initial=0.))    # what the model's own rule added this step
        held = 0
        if self.lock:
            rise = icm & (pol > cap)
            pol[rise] = cap[rise]                                       # in place: this is the model's own polarity array
            held = int(rise.sum())
        gain = float(np.max((pol - cap)[icm & known], initial=0.))      # after the lock: 0 in a lock arm
        self.pol_cap = dict(zip(self.addr, np.asarray(pol, float).tolist()))
        walls = np.asarray(fit['walls'], float)[:n]
        outer = walls > 1e-7
        self.lock_log.append(dict(t=round(t0 + dt, 8), held=held, excess=excess, gain=gain, icm=int(icm.sum()), icm_outer=int(np.sum(icm & outer)),
                                  icm_outer_apolar=int(np.sum(icm & outer & (pol < .5))),
                                  icm_outer_share=float(walls[icm].sum() / walls.sum()) if walls.sum() > 0. else 0.))
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=DT):
    arm = ARMS[job['arm']]
    settings = dict(SETTINGS, extra_division_rounds=1)
    if dt != DT:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    return EngulfCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=CH['beta'], inherit=CH['inherit'],
                        k=arm['k'], lock=arm.get('lock', False)), dev


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    model, dev = build(job, dt=dt)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = ecd.summarize(job, result, model, error, dev, marks=marks)
    m = len(result['snapshots'] if result else model.snapshots)
    out.update(k=model.k, lock=model.lock, lock_log=model.lock_log[-m:] if m else [])      # one move and one snapshot per step
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
ok_run, at, labels, state, time_at_cells, depth = irv.ok_run, irv.at, irv.labels, ecd.state, ecd.time_at_cells, ecd.depth


def control_record(seed):
    p = CONTROL / 'runs' / f'early128-{CLOCK}-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def inner_at(r, t):
    row = None if t is None else at(r['history'], t)
    return None if row is None else row['inner']


def icm_outside(r, t):
    """ICM-class cells with a face on the embryo's outside surface at a saved step."""
    row = None if t is None else at(r['layer_history'], t)
    return None if row is None else row['icm_out']


def label_changes(r, c):
    """Cells whose end label differs from the control's cell of the same address (None if the cells differ)."""
    a, b = labels(r), labels(c)
    return None if set(a) != set(b) else sum(a[x] != b[x] for x in a)


def readings(r):
    t64, t128 = time_at_cells(r, 64), time_at_cells(r, 128)
    return dict(t32=state(r, T32), at_64=state(r, t64), at_128=state(r, t128), end=state(r, END), census_end=tl.census(r, END),
                depth_end=depth(r), inner_peak=max(h['inner'] for h in r['history']), outside_64=icm_outside(r, t64),
                outside_128=icm_outside(r, t128), outside_end=icm_outside(r, END), rejected=r.get('rejected_steps'))


def score(table, control=None):
    control = control if control is not None else {k: control_record(k) for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    K = lambda a, k: key(dict(arm=a, clock=CLOCK, seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    whole = all(oc.finished(control.get(k)) for k in SEEDS)
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok_run(table[key(j)])),
                 surface=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and table[key(j)]['surface_area_max'] > 0.))
    out['E1'] = all(ok_run(table.get(key(j))) for j in jobs())
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    if whole:
        stats['control'] = [readings(control[k]) for k in SEEDS]
    for a in ARMS:
        if done[a]:
            stats[a] = [dict(readings(r), held=sum(x['held'] for x in r['lock_log']), gain_max=max(x['gain'] for x in r['lock_log'])) for r in R(a)]
    I = lambda a, where: [None if s[where] is None else s[where]['inner'] for s in stats[a]]
    reach = lambda xs, n: four(x is not None and x >= n for x in xs)
    if done['k15']:
        out['E2'] = reach(I('k15', 't32'), 12)
        out['E4'] = reach(I('k15', 'at_64'), MASS64)
        out['E5'] = reach(I('k15', 'at_128'), MASS128)
        if whole:
            changed = [label_changes(r, control[k]) for r, k in zip(R('k15'), SEEDS)]
            stats['k15_label_changes'] = changed
            out['E14'] = four(c is not None and c <= LABELS for c in changed)
    if done['k10']:
        out['E3'] = reach(I('k10', 'at_64'), MASS64)
    if done['lock']:
        out['E6'] = reach(I('lock', 'at_64'), MASS64)
        out['E12'] = reach([s['outside_128'] for s in stats['lock']], OUTSIDE)
    if done['lock_k10']:
        out['E7'] = reach(I('lock_k10', 'at_64'), MASS64)
    if done['lock_k15']:
        s = stats['lock_k15']
        out['E8'] = reach(I('lock_k15', 'at_64'), MASS64)
        out['E9'] = reach(I('lock_k15', 'at_128'), MASS128)
        out['E10'] = reach(I('lock_k15', 'end'), MASS_END)
        if done['k15']:
            out['E11'] = four(None not in (x, y) and x > y for x, y in zip(I('lock_k15', 'at_128'), I('k15', 'at_128')))
        if whole:
            ratio = [x['end']['water'] / c['end']['water'] for x, c in zip(s, stats['control'])]
            stats['lock_k15_water_ratio'] = ratio
            out['E13'] = all(x >= WATER for x in ratio)
        out['E15'] = four(x['census_end']['icm'] >= 16 and x['end']['side_cos'] is not None and x['end']['side_cos'] <= SIDE for x in s)
        out['E16'] = four(x['census_end']['icm_nanog'] >= 2 and x['census_end']['icm_gata6'] >= 2 for x in s)
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(ecd.__file__), Path(irv.__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__),
             Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__),
             Path(icm_ref.__file__), ROOT / 'benchmarks/blastocyst_power_network.py', ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/power_partition.py', ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/extracellular.py',
             ROOT / 'embryo/regulation.py', PROTOCOL, VERIFIER, TEST, *[CONTROL / 'runs' / f'early128-{CLOCK}-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clock=SETTINGS, arms=ARMS, chassis=CH,
        k_threshold=K_THRESHOLD, thresholds=dict(mass64=MASS64, mass128=MASS128, mass_end=MASS_END, outside=OUTSIDE, side=SIDE, water=WATER,
                                                 labels=LABELS), reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    order = sorted(jobs(), key=lambda j: -ARMS[j['arm']]['k'])                      # the strongest tension first
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


CHECK_MARKS = pi.CHECK_MARKS


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), marks=CHECK_MARKS)))


def check_table(made):
    """The build-check runs (history 1316, step 0.5) copied to the five histories, with the rows at the coarse marks
    repeated at the study's marks so that the scorer can read them."""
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
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  Only the mechanism's
    bookkeeping is asserted (cell number, k, the lock's action on polarity); no outcome is printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] for v in made.values()), 'alignment'
    step_gain = 1. - np.exp(-ref.K_POL * .5)                                       # the most one step can add
    for (a, c, _), v in made.items():
        arm = ARMS[a]
        assert len(v['shell']) == v['water_steps'] > 0 and any(s['body'] for s in v['shell']), (a, 'shell records')
        assert v['rate'] == 1. and v['hold'] is None and v['rounds'] == 1 and tuple(v['radial']) == tuple(od.ROUNDS), (a, 'chassis')
        assert v['k'] == arm['k'] and v['lock'] == bool(arm.get('lock')) and v['activate'] == 9., (a, 'settings')
        log = v['lock_log']
        assert at(v['history'], END)['cells'] == 128 and len(log) == len(v['history']), (a, 'cell number and lock records')
        assert all(abs(x['t'] - h['t']) < 1e-9 for x, h in zip(log, v['history'])), (a, 'lock records out of step')
        assert all(x['excess'] <= step_gain + 1e-9 for x in log), (a, 'a locked polarity was not carried by the model')
        if arm.get('lock'):
            assert max(x['gain'] for x in log) <= 1e-12, (a, 'an ICM-class cell gained polarity under the lock')
        else:
            assert sum(x['held'] for x in log) == 0, (a, 'the lock acted in an arm without it')
    table = check_table(made)
    if save:
        Path(save).write_text(json.dumps({json.dumps(list(k)): v for k, v in table.items()}))
    result = score(table, control={k: table[key(dict(arm='k10', clock=CLOCK, seed=k))] for k in SEEDS})
    missing = [k for k, v in result['outcomes'].items() if v is None]
    assert not missing, ('a forecast could not be scored', missing)
    assert all(control_record(k) is not None for k in SEEDS), 'archived control runs'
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
