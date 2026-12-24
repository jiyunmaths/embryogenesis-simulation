"""Trophectoderm/ICM layer, stage 1: does a position-driven Hippo-YAP switch give the embryo's TE/ICM pattern, and
what does FGF4 from the ICM only do to the EPI/PrE decision?

Design: docs/trophectoderm_layer_design.md.  Protocol: docs/trophectoderm_layer_protocol.md.

Each cell carries y (nuclear YAP), u (TE programme: CDX2/GATA3) and v (ICM programme: SOX2/OCT4), inherited by both
daughters.  From compaction (t = 4.5; before it y = 1, u = v = 0), with p the cell's own polarity held over the step:

    dy/dt = (p - y) / 0.5,   du/dt = (A(y) R(v) - u) / 1.5,   dv/dt = (A(1 - y) R(u) - v) / 1.5
    A(x) = x^2 / (x^2 + 0.5^2),   R(x) = 1 / (1 + (x / 0.2)^2)

TE: u > 0.4 and u > v; ICM: v > 0.4 and v > u; otherwise unresolved.  The switch is passive unless `fgf` is on: then
each cell's FGF4 secretion is multiplied by R(u), so TE cells stop secreting (receptors and uptake unchanged).

    arm         chassis                                             FGF4 from the ICM only
    ref_layer   frozen reference, early clock (oriented-division-v1 none-early)          no
    ref_fgf     the same                                                                  yes
    rad_layer   radial divisions, unequal inheritance, embryo sign, late clock
                (oriented-division-v1 radial_polar-supply)                                no
    rad_fgf     the same                                                                  yes

No model file is edited; the layer lives in this subclass.  64 cells, GPU energy gradient (declared).
Commands: check, register, run, score.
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
STUDY = 'trophectoderm-layer-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/trophectoderm_layer_protocol.md'
DESIGN = ROOT / 'docs/trophectoderm_layer_design.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-trophectoderm-layer-verify.py'
TEST = ROOT / 'tests/test_trophectoderm_layer_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS
T_C, TAU_Y, TAU, H, R_REP, CUT = 4.5, .5, 1.5, .5, .2, .4
SUB = 8                                                      # RK4 substeps per model step
CHASSIS = dict(ref=dict(beta=0., inherit=False, k=0., clock='early', old='none-early'),
               rad=dict(beta=od.RADIAL, inherit=True, k=pi.K, clock='supply', old='radial_polar-supply'))
ARMS = dict(ref_layer=dict(chassis='ref', fgf=False), ref_fgf=dict(chassis='ref', fgf=True),
            rad_layer=dict(chassis='rad', fgf=False), rad_fgf=dict(chassis='rad', fgf=True))
T32, T44, T64, MID = pi.T32, pi.T44, pi.T64, pi.MID
MARKS = pi.MARKS
WINDOW, HOLD = 3., 1.                                        # exposure events: matched within 3 units; status held 1 unit
FORECASTS = dict(L1=.45, L2=.70, L3=.85, L4=.50, L5=.80, L6=.45, L7=.70, L8=.75, L9=.75)


# ----------------------------------------------------------------------------- the switch
def act(x):
    x = np.clip(x, 0., None)
    return x * x / (x * x + H * H)


def rep(x):
    x = np.clip(x, 0., None)
    return 1. / (1. + (x / R_REP)**2)


def rhs(y, u, v, p):
    return (p - y) / TAU_Y, (act(y) * rep(v) - u) / TAU, (act(1. - y) * rep(u) - v) / TAU


def advance(y, u, v, p, t0, dt):
    """The switch from t0 to t0 + dt with polarity p held (only the part after compaction counts)."""
    span = (t0 + dt) - max(t0, T_C)
    if span <= 0.:
        return y, u, v
    p = np.clip(np.asarray(p, float), 0., 1.)
    h = span / SUB
    for _ in range(SUB):
        k1 = rhs(y, u, v, p)
        k2 = rhs(*(a + .5 * h * b for a, b in zip((y, u, v), k1)), p)
        k3 = rhs(*(a + .5 * h * b for a, b in zip((y, u, v), k2)), p)
        k4 = rhs(*(a + h * b for a, b in zip((y, u, v), k3)), p)
        y, u, v = (a + h / 6. * (b1 + 2. * b2 + 2. * b3 + b4) for a, b1, b2, b3, b4 in zip((y, u, v), k1, k2, k3, k4))
    return y, u, v


def classes(u, v):
    """1 TE, -1 ICM, 0 unresolved."""
    u, v = np.asarray(u, float), np.asarray(v, float)
    return np.where((u > CUT) & (u > v), 1, np.where((v > CUT) & (v > u), -1, 0))


class LayerCavity(od.OrientedCavity):
    """The chassis (OrientedCavity settings) with the TE/ICM switch and, optionally, FGF4 secretion repressed by u."""

    def __init__(self, params, beta=0., inherit=False, k=0., fgf=False):
        super().__init__(params, beta=beta, inherit=inherit, k=k)
        self.fgf = bool(fgf)
        self.addr, self.layer, self.layer_trace, self.fgf_steps = [''], {'': (1., 0., 0.)}, [], 0

    def divide(self, plan, addresses, batch, *rest):
        out = super().divide(plan, addresses, batch, *rest)
        self.layer = {a: self.layer[a] if a in self.layer else self.layer[a[:-1]] for a in out[0]}
        self.addr = list(out[0])
        return out

    def move(self, sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
        if len(self.addr) != len(sites):
            raise ValueError(('address list out of step with the cells', len(self.addr), len(sites)))
        t0 = self.snapshots[-1]['t'] if self.snapshots else 0.
        state = np.array([self.layer[a] for a in self.addr], float)
        y, u, v = advance(state[:, 0], state[:, 1], state[:, 2], pol, t0, dt)
        self.layer = {a: (float(a1), float(b1), float(c1)) for a, a1, b1, c1 in zip(self.addr, y, u, v)}
        self.layer_trace.append(dict(t=round(t0 + dt, 8), u=np.array(u, float), v=np.array(v, float), y=np.array(y, float)))
        return super().move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume)

    def secretion_factor(self, addresses):
        return rep(np.array([self.layer[a][1] for a in addresses], float))

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        if self.fgf:
            rates = np.array(rates, float)
            rates[:, 0] = rates[:, 0] * self.secretion_factor(self.grn_addresses)
            self.fgf_steps += 1
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=DT):
    arm = ARMS[job['arm']]
    ch = CHASSIS[arm['chassis']]
    settings = dict(CLOCKS[ch['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    return settings, ch, arm


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings, ch, arm = build(job, dt)
    dev = cs.device()
    model = LayerCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=ch['beta'], inherit=ch['inherit'],
                        k=ch['k'], fgf=arm['fgf'])
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def exposure_events(snaps, trace):
    """Changes of inside/outside status after compaction, held for HOLD units before and after (while the cell
    exists), and whether the cell takes the matching identity (TE outside, ICM inside) within WINDOW units."""
    events = []
    rows = [(s['t'], dict(zip(s['addresses'], s['inner'])), dict(zip(s['addresses'], classes(tr['u'], tr['v']).tolist())))
            for s, tr in zip(snaps, trace)]
    for k in range(1, len(rows)):
        t, inner, cls = rows[k]
        if t <= T_C:
            continue
        for a, now in inner.items():
            before = rows[k - 1][1].get(a)
            if before is None or bool(before) == bool(now):
                continue
            j, steady = k - 1, True
            while j >= 0 and rows[j][0] >= t - HOLD - 1e-9:
                if a in rows[j][1] and bool(rows[j][1][a]) != bool(before):
                    steady = False
                    break
                j -= 1
            later = [(tt, inn[a], cl[a]) for tt, inn, cl in rows[k:] if a in inn and tt <= t + WINDOW + 1e-9]
            if not steady or not all(bool(x[1]) == bool(now) for x in later if x[0] <= t + HOLD + 1e-9):
                continue                                     # a flicker, not a change of position
            want = -1 if now else 1
            match = None
            for tt, inn, cl in later:
                if bool(inn) != bool(now):
                    break
                if cl == want:
                    match = round(tt - t, 6)
                    break
            events.append(dict(address=a, t=t, inward=bool(now), match=match, start=cls[a]))
    return events


def summarize(job, result, model, error, dev, marks=MARKS):
    out = od.summarize(job, result, model, error, dev, marks=marks)
    snaps = result['snapshots'] if result else model.snapshots
    m = len(snaps)
    trace = model.layer_trace[-m:] if m else []
    aligned = len(trace) == m and all(len(tr['u']) == len(s['addresses']) and abs(tr['t'] - s['t']) < 1e-9 for tr, s in zip(trace, snaps))
    history, cells, steps = [], [], []
    if aligned:
        sixteen = [s['t'] for s in snaps if len(s['addresses']) == 16]
        keep = set(round(t, 8) for t in marks) | ({round(sixteen[-1], 8)} if sixteen else set())
        for s, tr in zip(snaps, trace):
            inner, cls = np.array(s['inner'], bool), classes(tr['u'], tr['v'])
            steps.append(dict(t=s['t'], addresses=s['addresses'], inner=''.join('1' if x else '0' for x in inner),
                              cls=''.join({1: 'T', -1: 'I', 0: 'U'}[int(c)] for c in cls)))      # for the verifier
            history.append(dict(t=s['t'], te_out=int(np.sum((cls == 1) & ~inner)), icm_out=int(np.sum((cls == -1) & ~inner)),
                                un_out=int(np.sum((cls == 0) & ~inner)), te_in=int(np.sum((cls == 1) & inner)),
                                icm_in=int(np.sum((cls == -1) & inner)), un_in=int(np.sum((cls == 0) & inner))))
            if round(s['t'], 8) in keep:
                cells.append(dict(t=s['t'], addresses=s['addresses'], inner=[bool(x) for x in s['inner']], labels=list(s['labels']),
                                  u=tr['u'].tolist(), v=tr['v'].tolist(), y=tr['y'].tolist()))
    out.update(layer_aligned=bool(aligned), fgf=model.fgf, fgf_steps=model.fgf_steps, layer_history=history, layer_cells=cells, layer_steps=steps,
               exposures=exposure_events(snaps, trace) if aligned else None, sixteen=cells[0]['t'] if cells and len(cells[0]['addresses']) == 16 else None)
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
    return next(c for c in r['layer_cells'] if abs(c['t'] - t) < 1e-9)


def census(r, t):
    """Identity by position at time t, and the NANOG/GATA6 labels of ICM-class cells."""
    c = at(r, t)
    cls = classes(c['u'], c['v'])
    inner, labels = np.array(c['inner'], bool), np.array(c['labels'])
    icm = cls == -1
    return dict(inner=int(inner.sum()), outer=int((~inner).sum()), te_out=int(np.sum((cls == 1) & ~inner)),
                icm_in=int(np.sum(icm & inner)), te_in=int(np.sum((cls == 1) & inner)), icm_out=int(np.sum(icm & ~inner)),
                icm=int(icm.sum()), icm_nanog=int(np.sum(icm & (labels == 1))), icm_gata6=int(np.sum(icm & (labels == -1))),
                nanog=int(np.sum(labels == 1)), gata6=int(np.sum(labels == -1)))


def pattern(c, share=.9):
    """At least `share` of inner cells ICM and of outer cells TE (an empty class passes)."""
    return (c['icm_in'] >= share * c['inner']) and (c['te_out'] >= share * c['outer'])


def nanog_share(c):
    d = c['icm_nanog'] + c['icm_gata6']
    return c['icm_nanog'] / d if d else None


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: oc.finished(r) and oc.clean(r) and r.get('layer_aligned')
    done = {a: all(oc.finished(table.get(key(dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k)))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok(table[key(j)])))
    out['L1'] = all(ok(table.get(key(j))) for j in jobs())
    R = lambda a: [table[key(dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=k))] for k in SEEDS]
    for a, full in done.items():
        if not full:
            continue
        runs = R(a)
        stats[a] = dict(**{f'census_{n}': [census(r, t) for r in runs] for n, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END))},
                        exposures=[r['exposures'] for r in runs], water_end=[oc.water(r, END) for r in runs],
                        opened=[r.get('opened') for r in runs], depth_end=[ic.placed(r).get('depth') for r in runs],
                        fgf_steps=[r['fgf_steps'] for r in runs])
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    if done['rad_layer']:
        s = stats['rad_layer']
        out['L2'] = four(pattern(c) for c in s['census_64'])
        out['L3'] = four(c['inner'] > 0 and c['icm_in'] < .5 * c['inner'] for c in s['census_32'])
        out['L7'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in s['census_64'])
    if done['ref_layer']:
        ev = [e for run in stats['ref_layer']['exposures'] for e in run if not e['inward'] and e['t'] >= T32]
        out['L4'] = bool(ev) and sum(e['match'] is not None for e in ev) >= .5 * len(ev)
        stats['ref_layer']['outward_events_after_32'] = dict(n=len(ev), matched=sum(e['match'] is not None for e in ev))
    if done['ref_layer'] and done['ref_fgf']:
        a, b = stats['ref_layer'], stats['ref_fgf']
        out['L5'] = four(y['gata6'] < x['gata6'] for x, y in zip(a['census_end'], b['census_end']))
        out['L9'] = four(abs(y - x) <= .1 * x for x, y in zip(a['water_end'], b['water_end']))
    if done['rad_fgf']:
        out['L6'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in stats['rad_fgf']['census_64'])
    if done['rad_layer'] and done['rad_fgf']:
        pairs = zip(stats['rad_layer']['census_64'], stats['rad_fgf']['census_64'])
        out['L8'] = four(nanog_share(y) is not None and nanog_share(x) is not None and nanog_share(y) > nanog_share(x) for x, y in pairs)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(oc.__file__), Path(cs.__file__), Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__),
             Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', ROOT / 'embryo/extracellular_amount.py', PROTOCOL, DESIGN, VERIFIER, TEST,
             *[OLD / 'runs' / f"{CHASSIS[c]['old']}-{k}.json" for c in CHASSIS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, chassis=CHASSIS,
        layer=dict(t_c=T_C, tau_y=TAU_Y, tau=TAU, h=H, r=R_REP, cut=CUT, substeps=SUB, window=WINDOW, hold=HOLD),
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


def cmd_check(workers=1):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CHASSIS[ARMS[a]['chassis']]['clock'], seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] and v['exposures'] is not None for v in made.values())
    assert all((v['fgf_steps'] > 0) == ARMS[a]['fgf'] for (a, c, _), v in made.items()), 'the FGF4 rule'
    assert all(len(v['layer_cells']) == 1 + len(CHECK_MARKS) for v in made.values()), 'marks'
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    result = score(table)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
