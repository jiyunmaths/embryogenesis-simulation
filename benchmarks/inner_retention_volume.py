"""What expels the inner cells: cavity volume, time, fill rate or cell number? (inner-retention-volume-v1)

Protocol: docs/inner_retention_volume_protocol.md.  Radial chassis with the passive stage-1 TE/ICM layer
(benchmarks/trophectoderm_layer.py, imported unchanged), late clock (pump on at t = 18, 19-22 inner cells at 64
cells).  Every arm is identical to `grow` until its change takes effect.

    arm            change                                                                  step
    grow           none: the chassis, run again (oriented-division-v1 radial_polar-supply)  0.125
    hold50         pump capacity x 0 once the cavity holds 50 pL: the water solver then     0.125
    hold150        keeps the total water constant (the pump just balances the leak);        0.125
    hold270        the same at 150 and 270 pL                                               0.125
    half           pump capacity x 0.5 throughout (half the fill rate)                      0.125
    grow128        one more division round (128 cells), same pump                           0.125

Trimmed after Codex's pilot (inner-expulsion-pilot-v1, read before registration; review in
reviews/2026-12-12-claude-inner-expulsion-pilot-review.md): the fine-step pair it already covers is dropped.  The hold is the capacity cut of lumen-sign-v1, triggered by volume instead of time.  Records added per water step:
the cavity pressure, the embryo radius, the thickness of the outer cells (volume / free surface), and where the
ICM-class cells are (how many are exposed, how much of their surface is free, their share of the cavity lining).  No model file
is edited.  GPU energy gradient (declared).  Commands: check, register, run, score.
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
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import pocket_body as pb
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'inner-retention-volume-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/inner_retention_volume_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-inner-retention-volume-verify.py'
TEST = ROOT / 'tests/test_inner_retention_volume_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCK = 'supply'
SETTINGS = pc.VARIANTS[CLOCK]
CH = tl.CHASSIS['rad']
ARMS = dict(grow=dict(), hold50=dict(hold=50.), hold150=dict(hold=150.), hold270=dict(hold=270.), half=dict(rate=.5),
            grow128=dict(rounds=1))
T32, T44, T64, MID = tl.T32, tl.T44, tl.T64, tl.MID
MARKS = tl.MARKS
V0, VOLUMES = 10., (150., 270.)                              # pL: the reference state, and the volumes compared
FORECASTS = dict(N1=.70, N2=.85, N3=.92, N4=.45, N5=.65, N6=.80, N7=.70, N8=.80, N9=.60, N10=.75, N11=.85)


# ----------------------------------------------------------------------------- the model
class RetentionCavity(tl.LayerCavity):
    """The stage-1 chassis with a pump-capacity factor (`rate`) and a hold of the cavity water at `hold` pL."""

    def __init__(self, params, beta=0., inherit=False, k=0., rate=1., hold=None):
        if not 0. < rate <= 1. or (hold is not None and hold <= 0.):
            raise ValueError('rate must be in (0, 1] and hold positive')
        super().__init__(params, beta=beta, inherit=inherit, k=k, fgf=False)
        self.rate, self.hold, self.held_from, self.held_steps, self.shell = float(rate), hold, None, 0, []

    def factor(self):
        return 0. if self.held_from is not None else self.rate

    def pump_capacity(self):
        native = super().pump_capacity()
        factor = self.factor()
        if factor == 1.:
            return native
        if native is None:
            raise ValueError('the pump cut needs a finite pump capacity')
        return lambda seconds: factor * native(seconds)

    def shell_row(self, t, g):
        """The cavity and the outer layer at the start of a water step (None before a body exists)."""
        if not self.nb:
            return dict(t=t, water_pl=self.total_um3 / 1000., body=False)
        n, fit = len(self.cell_rho), self.full_fit
        um = self.p.length_um_per_unit(g.dry_volume) / pb.R0
        walls, vols = np.asarray(fit['walls'][:n], float), np.asarray(fit['volumes'][:n], float)
        outer = walls > 1e-7
        thick = vols[outer] / walls[outer] * um
        b = int(np.argmax(self.body_water))
        # where the ICM-class cells are: how many have any free surface, how much of their surface is free, how much of
        # the embryo's surface and of the cavity's lining they make up, and which side of the cavity they are on
        state = np.array([self.layer[a] for a in self.addr], float)
        icm = tl.classes(state[:, 1], state[:, 2]) == -1
        contact = np.asarray(fit['areas'], float)[:n].sum(axis=1)
        share = walls / np.maximum(walls + contact, 1e-300)
        faces, cells = self.body_faces(g, n)[b]
        area = np.asarray(g.areas, float)[faces]
        centre, centres = np.asarray(fit['vol_ctrs'][n + b], float), np.asarray(fit['vol_ctrs'][:n], float)
        cos = None
        if icm.any() and np.linalg.norm(centre) > 0.:
            mean = centres[icm].mean(axis=0)
            if np.linalg.norm(mean) > 0.:
                cos = float(mean @ centre / (np.linalg.norm(mean) * np.linalg.norm(centre)))
        return dict(t=t, water_pl=self.total_um3 / 1000., body=True, pressure_pa=float(self.body_pressure()[b]),
                    ambient_pa=float(self.ambient_pa(self.total_um3)), radius_um=float(fit['r_env']) * um, outer=int(outer.sum()),
                    thickness_median_um=float(np.median(thick)), thickness_min_um=float(thick.min()),
                    thickness_low_um=float(np.quantile(thick, .1)),
                    icm=int(icm.sum()), icm_exposed=int(np.sum(icm & outer)),
                    icm_free_share=float(share[icm].mean()) if icm.any() else None,
                    icm_surface_share=float(walls[icm].sum() / walls.sum()),
                    icm_lining_share=float(area[icm[np.asarray(cells, int)]].sum() / area.sum()) if len(faces) and area.sum() > 0. else None,
                    icm_side_cos=cos)

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        if self.hold is not None and self.held_from is None and self.total_um3 / 1000. >= self.hold:
            self.held_from = float(t)
        self.held_steps += self.held_from is not None
        if t + dt > self.p.activate:
            self.shell.append(self.shell_row(round(float(t + dt), 8), g))
        return super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=None):
    arm = ARMS[job['arm']]
    step = arm.get('dt', DT) if dt is None else dt
    settings = dict(SETTINGS)
    if arm.get('rounds'):
        settings['extra_division_rounds'] = arm['rounds']
    dev = cs.device()
    return RetentionCavity(rm.params(job['seed'], dt=step, end=END, gradient_device=dev, **settings), beta=CH['beta'],
                           inherit=CH['inherit'], k=CH['k'], rate=arm.get('rate', 1.), hold=arm.get('hold')), dev


def simulate(job, dt=None):
    import torch
    torch.set_num_threads(1)
    model, dev = build(job, dt=dt)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = tl.summarize(job, result, model, error, dev, marks=marks)
    out.pop('exposures', None)
    out.update(rate=model.rate, hold=model.hold, held_from=model.held_from, held_steps=model.held_steps, shell=model.shell,
               water_steps=len(model.lens_trace), step=model.p.dt, rounds=model.p.extra_division_rounds)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def ok_run(r):
    """Finished with a clean solver, a closed water ledger and complete records (the surface flag is reported apart)."""
    if not oc.finished(r) or r['status']:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return bool(r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9 and r.get('layer_aligned') and len(r.get('shell', [])) == r.get('water_steps')
                and r.get('water_steps', 0) > 0 and (r['held_from'] is not None) == (r['hold'] is not None))


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def inner(r, t=END):
    return at(r['history'], t)['inner']


def time_at_volume(r, v):
    """The first saved time at which the cavity water is at least v pL (None if never)."""
    row = next((h for h in r['history'] if h['water_pl'] >= v), None)
    return None if row is None else row['t']


def inner_at_volume(r, v):
    t = time_at_volume(r, v)
    return None if t is None else inner(r, t)


def kept(r, t0, t1):
    """Of the cells inner at t0: the mean share of each one's descendants (itself included) that are inner at t1,
    and the number of cells inner at t0.  (None, 0) if no cell was inner or a record is missing."""
    a, b = at(r['layer_steps'], t0), at(r['layer_steps'], t1)
    if a is None or b is None:
        return None, 0
    start = [x for x, i in zip(a['addresses'], a['inner']) if i == '1']
    now = dict(zip(b['addresses'], b['inner']))
    shares = []
    for x in start:
        line = [now[y] == '1' for y in now if y.startswith(x)]
        if line:
            shares.append(sum(line) / len(line))
    return (float(np.mean(shares)), len(start)) if shares else (None, len(start))


def kept_at_volume(r, v):
    """Lineage share kept between the reference state (water first at V0) and the first step at v pL."""
    t0, t1 = time_at_volume(r, V0), time_at_volume(r, v)
    return None if t0 is None or t1 is None else kept(r, t0, t1)[0]


def labels(r, t=END):
    c = at(r['cells'], t)
    return dict(zip(c['addresses'], c['labels']))


def replay_match(r, old):
    if old is None or not oc.finished(r) or not oc.finished(old):
        return False
    for t in MARKS:
        a, b = at(r['cells'], t), at(old['cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels'] or list(a['inner']) != list(b['inner']):
            return False
    return abs(oc.water(r, END) - oc.water(old, END)) <= .01


def old_record(seed):
    p = OLD / 'runs' / f'radial_polar-{CLOCK}-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def shell_at(r, t):
    row = at(r.get('shell', []), t)
    return row if row and row.get('body') else None


def score(table, old=None):
    old = old if old is not None else {k: old_record(k) for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    K = lambda a, k: key(dict(arm=a, clock=CLOCK, seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok_run(table[key(j)])),
                 surface=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and table[key(j)]['surface_area_max'] > 0.))
    out['N1'] = all(ok_run(table.get(key(j))) for j in jobs())
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    for a in ARMS:
        if not done[a]:
            continue
        runs = R(a)
        stats[a] = dict(
            inner_end=[inner(r) for r in runs], cells_end=[at(r['history'], END)['cells'] for r in runs], water_end=[oc.water(r, END) for r in runs],
            held_from=[r['held_from'] for r in runs],
            inner_at_volume={f'{v:g}': [inner_at_volume(r, v) for r in runs] for v in (V0, *VOLUMES)},
            time_at_volume={f'{v:g}': [time_at_volume(r, v) for r in runs] for v in (V0, *VOLUMES)},
            kept_at_volume={f'{v:g}': [kept_at_volume(r, v) for r in runs] for v in VOLUMES},
            kept_end=[None if time_at_volume(r, V0) is None else kept(r, time_at_volume(r, V0), END)[0] for r in runs],
            shell={f'{v:g}': [shell_at(r, time_at_volume(r, v)) if time_at_volume(r, v) is not None else None for r in runs] for v in VOLUMES},
            shell_end=[shell_at(r, END) for r in runs])
        if ARMS[a].get('hold'):
            onset = [r['held_from'] for r in runs]              # the saved state at which the hold took effect
            stats[a].update(hold_time=onset, inner_at_hold=[None if t is None else inner(r, t) for r, t in zip(runs, onset)],
                            water_at_hold=[None if t is None else oc.water(r, t) for r, t in zip(runs, onset)],
                            kept_hold=[None if t is None else kept(r, t, END)[0] for r, t in zip(runs, onset)])
    if done['grow']:
        stats['grow']['replay'] = [replay_match(r, old.get(k)) for r, k in zip(R('grow'), SEEDS)]
        out['N2'] = all(stats['grow']['replay'])
    gain = lambda a, b: [x - y for x, y in zip(stats[a]['inner_end'], stats[b]['inner_end'])]
    if done['grow'] and done['hold150']:
        out['N3'] = four(d >= 6 for d in gain('hold150', 'grow'))
        same = [None if set(labels(x)) != set(labels(y)) else sum(labels(x)[c] != labels(y)[c] for c in labels(x)) for x, y in zip(R('grow'), R('hold150'))]
        stats['hold150']['changed_end'] = same
        out['N10'] = four(s == 0 for s in same)
    if done['hold150']:
        out['N4'] = four(x is not None and x >= .75 for x in stats['hold150']['kept_hold'])
    if done['hold50']:
        out['N5'] = four(n >= 15 for n in stats['hold50']['inner_end'])
    if done['grow'] and done['hold270']:
        out['N6'] = four(d >= 4 for d in gain('hold270', 'grow'))
    if done['grow'] and done['half']:
        rows = []
        for x, y in zip(R('grow'), R('half')):
            t = time_at_volume(y, 150.)
            n_half, n_volume = inner_at_volume(y, 150.), inner_at_volume(x, 150.)
            n_time = None if t is None else inner(x, t)
            rows.append(dict(t=t, half=n_half, grow_same_volume=n_volume, grow_same_time=n_time))
        stats['half']['rate_test'] = rows
        out['N7'] = four(None not in (r['half'], r['grow_same_volume'], r['grow_same_time'])
                         and abs(r['half'] - r['grow_same_volume']) < abs(r['half'] - r['grow_same_time']) for r in rows)
    if done['grow'] and done['grow128']:
        out['N8'] = four(x is not None and y is not None and y > x
                         for x, y in zip(stats['grow']['kept_at_volume']['270'], stats['grow128']['kept_at_volume']['270']))
    if done['grow128']:
        out['N9'] = four(n >= 12 for n in stats['grow128']['inner_end'])
    if done['grow'] and done['grow128']:                     # half-size cells: more than twice the count is more inner volume
        out['N11'] = four(y > 2 * x for x, y in zip(stats['grow']['inner_end'], stats['grow128']['inner_end']))
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__),
             Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             ROOT / 'benchmarks/blastocyst_power_network.py', ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', ROOT / 'embryo/power_partition.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/extracellular.py', ROOT / 'embryo/regulation.py',
             PROTOCOL, VERIFIER, TEST, *[OLD / 'runs' / f'radial_polar-{CLOCK}-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clock=SETTINGS, arms=ARMS, chassis=CH,
        informed_by='inner-expulsion-pilot-v1 (read before registration)', reference_volume=V0, volumes=VOLUMES, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    order = sorted(jobs(), key=lambda j: (not ARMS[j['arm']].get('rounds'), 'dt' not in ARMS[j['arm']]))    # the slow runs first
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


CHECK_MARKS = pi.CHECK_MARKS


def check_one(job):
    dt = .25 if 'dt' in ARMS[job['arm']] else .5
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=dt), marks=CHECK_MARKS)))


def check_table(made):
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity'], run['shell'], run['layer_steps']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    return table


def cmd_check(workers=1, save=None):
    """History 1316 at step 0.5 (0.25 for the fine arms), every arm in full, on the GPU, through summary and scoring.
    Only the mechanism's bookkeeping is asserted (the water plateau, the cell number); no outcome is printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] for v in made.values()), 'alignment'
    for (a, c, _), v in made.items():
        arm = ARMS[a]
        assert len(v['shell']) == v['water_steps'] > 0 and any(s['body'] for s in v['shell']), (a, 'shell records')
        assert v['rate'] == arm.get('rate', 1.) and v['hold'] == arm.get('hold') and v['rounds'] == arm.get('rounds', 0), (a, 'settings')
        assert (v['held_from'] is not None) == ('hold' in arm) and (v['held_steps'] > 0) == ('hold' in arm), (a, 'hold trigger')
        assert at(v['history'], END)['cells'] == (128 if arm.get('rounds') else 64), (a, 'cell number')
        if 'hold' in arm:
            later = [h['water_pl'] for h in v['history'] if h['t'] > v['held_from'] + v['step'] + 1e-9]
            assert later and max(later) - min(later) < .05 and arm['hold'] <= later[0] < arm['hold'] + 30., (a, 'water plateau', later[:2])
    table = check_table(made)
    if save:
        Path(save).write_text(json.dumps({json.dumps(list(k)): v for k, v in table.items()}))
    result = score(table, old={k: table[key(dict(arm='grow', clock=CLOCK, seed=k))] for k in SEEDS})
    missing = [k for k, v in result['outcomes'].items() if v is None]
    assert not missing, ('a forecast could not be scored', missing)
    assert all(old_record(k) is not None for k in SEEDS), 'archived chassis runs'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')
    return made


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1); c.add_argument('--save', default=None)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers, args.save)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
