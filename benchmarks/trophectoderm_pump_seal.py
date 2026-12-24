"""Trophectoderm/ICM layer, stage 2: identity keys the water pump and the junction seal (trophectoderm-pump-seal-v1).

Design: docs/trophectoderm_layer_design.md (stage 2).  Protocol: docs/trophectoderm_pump_seal_protocol.md.  The
stage-1 switch (benchmarks/trophectoderm_layer.py, imported unchanged, FGF4 secretion unchanged) gives each cell a
class: TE, ICM or unresolved.  The model's water network has two rules keyed on position (an outer cell is one on any
rim contact):

    pump      a cell-cell contact pumps at 0.5 x (outer cells in the pair), the 'polar' gate; a cavity body pumps
              through its faces with outer cells, weighted by face area
    opening   a contact's seed opens at theta c / cbrt(seed), times `junction_barrier` on outer-outer contacts

Stage 2 keys them on the TE class instead:

    pump 'te'      0.5 x (TE-class cells in the pair); a body pumps through its faces with TE-class cells
    seal 'te'      the opening pressure of TE-TE contacts (both cells TE class) is multiplied by BARRIER = 2

    arm        pump       seal
    pos        position   none                 the chassis, run again (oriented-division-v1 radial_polar)
    te_pump    TE class   none
    te_seal    position   TE-TE x 2
    te_both    TE class   TE-TE x 2            stage 2 as designed
    pos_seal   position   outer-outer x 2      the model's own junction_barrier option

on the radial chassis (radial divisions, unequal polarity inheritance, embryo sign) with both cavity clocks: 'early'
(pump on at 32 cells, t = 9.125) and 'supply' (pump on at t = 18).  The classes used at a water step are those at
the step start, as for the model's own position keys.  No model file is edited: the network the model builds is
re-keyed in a subclass, which first checks that it reproduces the model's position keys.  64 cells, GPU energy
gradient (declared).  Commands: check, register, run, score.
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
STUDY = 'trophectoderm-pump-seal-v1'
OUT, OLD = BENCH / STUDY, BENCH / 'oriented-division-v1'
PROTOCOL = ROOT / 'docs/trophectoderm_pump_seal_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-trophectoderm-pump-seal-verify.py'
TEST = ROOT / 'tests/test_trophectoderm_pump_seal_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS = pc.VARIANTS                                         # early: pump on at 9.125; supply: on at 18
CH = tl.CHASSIS['rad']                                       # radial divisions, inheritance, k 0.725
BARRIER = 2.
PUMPS, SEALS = ('position', 'te'), (None, 'position', 'te')
ARMS = dict(pos=('position', None), te_pump=('te', None), te_seal=('position', 'te'), te_both=('te', 'te'),
            pos_seal=('position', 'position'))
STAGE2 = ('te_pump', 'te_seal', 'te_both', 'pos_seal')
T32, T44, T64, MID = tl.T32, tl.T44, tl.T64, tl.MID
MARKS = tl.MARKS
MASS = 8                                                     # an inner mass, as in oriented-division-v1
VOLUMES = (150., 270.)                                       # pL: retention is also compared at equal cavity volume
FORECASTS = dict(M1=.80, M2=.80, M3=.85, M4=.20, M5=.55, M6=.75, M7=.80, M8=.30, M9=.07, M10=.15, M11=.55, M12=.30, M13=.75)


# ----------------------------------------------------------------------------- the re-keyed model
def letter(u, v):
    """'T' (TE class), 'I' (ICM class) or 'U' (unresolved): the stage-1 classes."""
    return 'T' if (u > tl.CUT and u > v) else 'I' if (v > tl.CUT and v > u) else 'U'


def pair_class(letters):
    return ''.join(sorted(letters))


class PumpSealCavity(tl.LayerCavity):
    """The stage-1 chassis with the pump gate and the opening barrier keyed on the TE class (or left on position)."""

    def __init__(self, params, beta=0., inherit=False, k=0., pump='position', seal=None):
        if pump not in PUMPS or seal not in SEALS:
            raise ValueError(f'unknown pump {pump!r} or seal {seal!r}')
        if params.pump_gate != 'polar':
            raise ValueError('the position rule is the polar gate')
        if params.junction_barrier != (BARRIER if seal == 'position' else 1.):
            raise ValueError('junction_barrier must be BARRIER for the position seal and 1 otherwise')
        super().__init__(params, beta=beta, inherit=inherit, k=k, fgf=False)
        self.pump, self.seal = pump, seal
        self.key_trace, self.lining, self.promotions, self.built = [], [], [], 0

    def letters(self, names):
        return {a: letter(self.layer[a][1], self.layer[a][2]) for a in names}

    def rekey(self, net, pairs, rim, faces):
        """Re-key the model's network in place.  pairs: the cell-cell contacts (network nodes 0..m-1), rim their rim
        flags; faces: per body, (names of the cells facing it, face areas).  Returns the identity and position gates."""
        m = len(pairs)
        outer = {c for pair, r in zip(pairs, rim) if r for c in pair}
        let = self.letters(self.addr)
        te = {a: x == 'T' for a, x in let.items()}
        te_n = np.array([te[a] + te[b] for a, b in pairs], float)
        out_n = np.array([(a in outer) + (b in outer) for a, b in pairs], float)
        share = lambda flags, area: float(area @ flags / area.sum()) if len(area) and area.sum() > 0. else 0.
        ident = np.r_[.5 * te_n, [share(np.array([te[a] for a in names], float), area) for names, area in faces]]
        posit = np.r_[.5 * out_n, [share(np.array([a in outer for a in names], float), area) for names, area in faces]]
        if not np.allclose(net.source, posit, rtol=0., atol=1e-12):
            raise ValueError(('position gate not reproduced', self.lens_age))
        k = np.asarray(net.k, float)
        cls = np.array([let[a] for a in self.addr])
        is_outer = np.array([a in outer for a in self.addr], bool)
        self.key_trace.append(dict(
            t=round(float(self.lens_age), 8), contacts=m, bodies=len(faces),
            te=int(np.sum(cls == 'T')), icm=int(np.sum(cls == 'I')), un=int(np.sum(cls == 'U')), outer=int(is_outer.sum()),
            te_inner=int(np.sum((cls == 'T') & ~is_outer)), nonte_outer=int(np.sum((cls != 'T') & is_outer)),
            pump_position=float(k @ posit), pump_identity=float(k @ ident), pump_differ=float(k @ np.abs(ident - posit)),
            sealed_position=int(np.sum(out_n == 2.)), sealed_identity=int(np.sum(te_n == 2.)),
            sealed_both=int(np.sum((out_n == 2.) & (te_n == 2.)))))
        if self.pump == 'te':
            net.source = ident
        if self.seal == 'te':
            net.opening = np.r_[np.asarray(net.opening[:m], float) * np.where(te_n == 2., BARRIER, 1.), net.opening[m:]]
        self.built += 1
        return ident, posit

    def lens_network(self, g, supply, rho, seal):
        net, kinds = super().lens_network(g, supply, rho, seal)
        self.rekey(net, list(g.pairs), np.asarray(g.rim, bool), [])
        return net, kinds

    def body_network(self, g, supply, rho, seal):
        net, kinds, cc, pairs = super().body_network(g, supply, rho, seal)
        faces = [([next(x for x in g.pairs[f] if not pb.is_body(x)) for f in fs], np.asarray(g.areas, float)[fs])
                 for fs, _ in self.body_faces(g, len(self.cell_rho))]
        self.rekey(net, pairs, np.asarray(g.rim, bool)[cc], faces)
        return net, kinds, cc, pairs

    def lining_rows(self, g, t):
        """Each body at the step start: the classes of the cells lining it and which side the ICM-class cells are on."""
        n = len(self.cell_rho)
        fit, rows = self.full_fit, []
        cls = np.array([letter(self.layer[a][1], self.layer[a][2]) for a in self.addr])
        centres, inner = np.asarray(fit['vol_ctrs'][:n], float), np.asarray(fit['walls'][:n], float) <= 1e-7
        for b, (fs, cells) in enumerate(self.body_faces(g, n)):
            c = np.asarray(fit['vol_ctrs'][n + b], float)
            d = float(np.linalg.norm(c))

            def side(mask):
                if not mask.any() or d == 0.:
                    return None
                mean = centres[mask].mean(axis=0)
                norm = float(np.linalg.norm(mean))
                return float(mean @ c / (norm * d)) if norm > 0. else None
            area, who = np.asarray(g.areas, float)[fs], cls[np.asarray(cells, int)]
            total = float(area.sum())
            rows.append(dict(t=t, id=int(self.body_ids[b]), water=float(self.body_water[b]), depth=d / float(fit['r_env']),
                             lining={x: int(np.sum(who == x)) for x in 'TIU'},
                             area={x: float(area[who == x].sum() / total) if total > 0. else None for x in 'TIU'},
                             icm_lining_inner=int(np.sum((who == 'I') & inner[np.asarray(cells, int)])),
                             icm_cos=side(cls == 'I'), icm_inner_cos=side((cls == 'I') & inner)))
        return rows

    def lens_step(self, t, g, fluid, stress, supply, rho, seal, dt):
        start, let = len(self.lens_events), self.letters(self.addr)
        if t + dt > self.p.activate:
            self.lining.append(dict(t=round(float(t + dt), 8), bodies=self.lining_rows(g, round(float(t + dt), 8)) if self.nb else []))
        out = super().lens_step(t, g, fluid, stress, supply, rho, seal, dt)
        for e in self.lens_events[start:]:
            e['cls'] = pair_class(let[a] for a in e['pair'])
        return out

    def add_body(self, sites, fit, bounds, position, water, lens_water, pair_sites, t, cause, pair):
        if len(self.addr) != len(sites):
            raise ValueError(('address list out of step with the cells', len(self.addr), len(sites)))
        names = [self.addr[i] for i in pair]
        let = self.letters(names)
        walls = fit.get('walls') if isinstance(fit, dict) else None
        ok = super().add_body(sites, fit, bounds, position, water, lens_water, pair_sites, t, cause, pair)
        self.promotions.append(dict(t=float(t), pair=names, cls=pair_class(let[a] for a in names), cause=cause, accepted=bool(ok),
                                    outer=None if walls is None else int(sum(float(walls[i]) > 1e-7 for i in pair)),
                                    depth=self.body_log[-1].get('depth') if ok else None))
        return ok


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=c, seed=k) for a in ARMS for c in CLOCKS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=DT):
    settings = dict(CLOCKS[job['clock']])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    pump, seal = ARMS[job['arm']]
    if seal == 'position':
        settings['junction_barrier'] = BARRIER
    dev = cs.device()
    return PumpSealCavity(rm.params(job['seed'], dt=dt, end=END, gradient_device=dev, **settings), beta=CH['beta'],
                          inherit=CH['inherit'], k=CH['k'], pump=pump, seal=seal), dev


def simulate(job, dt=DT):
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
    events = result['lens_events'] if result else model.lens_events
    out.update(pump=model.pump, seal=model.seal, built=model.built, water_steps=len(model.lens_trace),
               key_trace=model.key_trace, lining=model.lining, promotions=model.promotions,
               lens_events=[{x: e.get(x) for x in ('t', 'event', 'pair', 'kind', 'cls', 'radius')} for e in events],
               activate=model.p.activate, junction_barrier=model.p.junction_barrier)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
census = tl.census


def ok_run(r):
    """Finished with a clean solver, a closed water ledger and complete records.  A body touching the embryo surface
    (oc.clean's last condition) is reported apart: two of the archived early-clock chassis runs have it."""
    if not oc.finished(r) or r['status']:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return bool(r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9 and r.get('layer_aligned') and r.get('built', 0) > 0
                and r.get('built') == r.get('water_steps') and len(r.get('lining', [])) == r.get('built'))


def origin(r):
    """The contact where the first cavity body was promoted: dict(t, pair, cls, outer, depth), or None."""
    return next((p for p in r.get('promotions', []) if p['accepted']), None)


def first_open(r):
    return next((e for e in r.get('lens_events', []) if e['event'] == 'open'), None)


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def inner(r, t):
    return at(r['history'], t)['inner']


def inner_at_volume(r, v):
    """Inner cells at the first step at which the cavity water reaches v pL (None if it never does)."""
    row = next((h for h in r['history'] if h['water_pl'] >= v), None)
    return None if row is None else row['inner']


def depth(r, t):
    row = at(r['cavity'], t)
    return None if row is None else row.get('depth')


def labels(r, t):
    c = at(r['cells'], t)
    return dict(zip(c['addresses'], c['labels']))


def changed(a, b, t):
    """Cells whose label differs between two runs at time t (None if the addresses differ)."""
    x, y = labels(a, t), labels(b, t)
    return None if set(x) != set(y) else sum(x[c] != y[c] for c in x)


def lining_at(r, t):
    """The lining record of the largest body at the start of the water step ending at t, or None."""
    row = at(r.get('lining', []), t)
    if row is None or not row['bodies']:
        return None
    return max(row['bodies'], key=lambda b: b['water'])


def replay_match(r, old):
    """The control run equals the archived chassis run: addresses, labels and inner flags at every mark, and the
    water at the end within 0.01 pL."""
    if old is None or not oc.finished(r) or not oc.finished(old):
        return False
    for t in MARKS:
        a, b = at(r['cells'], t), at(old['cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels'] or list(a['inner']) != list(b['inner']):
            return False
    return abs(oc.water(r, END) - oc.water(old, END)) <= .01


def old_record(clock, seed):
    p = OLD / 'runs' / f'radial_polar-{clock}-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def score(table, old=None):
    old = old if old is not None else {(c, k): old_record(c, k) for c in CLOCKS for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    K = lambda a, c, k: key(dict(arm=a, clock=c, seed=k))
    done = {(a, c): all(oc.finished(table.get(K(a, c, k))) for k in SEEDS) for a in ARMS for c in CLOCKS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok_run(table[key(j)])),
                 surface=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and table[key(j)]['surface_area_max'] > 0.))
    out['M1'] = all(ok_run(table.get(key(j))) if table.get(key(j)) is not None else False for j in jobs())
    R = lambda a, c: [table[K(a, c, k)] for k in SEEDS]
    four = lambda flags: sum(bool(x) for x in flags) >= 4
    three = lambda flags: sum(bool(x) for x in flags) >= 3
    for (a, c), full in done.items():
        if not full:
            continue
        runs = R(a, c)
        stats[f'{a}-{c}'] = dict(
            origin=[origin(r) for r in runs], first_open=[first_open(r) for r in runs],
            inner={f'{t:g}': [inner(r, t) for r in runs] for t in MARKS},
            inner_at_volume={f'{v:g}': [inner_at_volume(r, v) for r in runs] for v in VOLUMES},
            census={f'{t:g}': [census(r, t) for r in runs] for t in MARKS},
            depth={f'{t:g}': [depth(r, t) for r in runs] for t in (T64, MID, END)},
            lining={f'{t:g}': [lining_at(r, t) for r in runs] for t in (MID, END)},
            water_end=[oc.water(r, END) for r in runs],
            onset_key=[r['key_trace'][0] if r.get('key_trace') else None for r in runs])
    for c in CLOCKS:
        if done['pos', c]:
            stats[f'pos-{c}']['replay'] = [replay_match(r, old.get((c, k))) for r, k in zip(R('pos', c), SEEDS)]
    if all(done['pos', c] for c in CLOCKS):
        out['M2'] = all(x for c in CLOCKS for x in stats[f'pos-{c}']['replay'])
    icm = lambda o: o is not None and 'I' in o['cls']
    if done['te_both', 'supply']:
        out['M3'] = four(icm(o) for o in stats['te_both-supply']['origin'])
    if done['te_both', 'early']:
        out['M4'] = three(icm(o) for o in stats['te_both-early']['origin'])
    if done['te_seal', 'early'] and done['pos_seal', 'early']:
        same = [x is not None and y is not None and sorted(x['pair']) == sorted(y['pair'])
                for x, y in zip(stats['te_seal-early']['origin'], stats['pos_seal-early']['origin'])]
        stats['seal_same_origin_early'] = same
        out['M5'] = three(same)
    for c in CLOCKS:
        if not done['pos', c]:
            continue
        ctrl = R('pos', c)
        for a in STAGE2:
            if not done[a, c]:
                continue
            st, runs = stats[f'{a}-{c}'], R(a, c)
            st['same_origin'] = [origin(x) is not None and origin(y) is not None and sorted(origin(x)['pair']) == sorted(origin(y)['pair'])
                                 for x, y in zip(ctrl, runs)]
            st['changed'] = {f'{t:g}': [changed(x, y, t) for x, y in zip(ctrl, runs)] for t in (T64, MID, END)}
            st['open_delay'] = [None if first_open(x) is None or first_open(y) is None else first_open(y)['t'] - first_open(x)['t']
                                for x, y in zip(ctrl, runs)]
            st['water_ratio'] = [oc.water(y, END) / oc.water(x, END) for x, y in zip(ctrl, runs)]
            st['inner_gain'] = {f'{t:g}': [inner(y, t) - inner(x, t) for x, y in zip(ctrl, runs)] for t in (T64, MID, END)}
            st['inner_gain_volume'] = {f'{v:g}': [None if inner_at_volume(x, v) is None or inner_at_volume(y, v) is None
                                                  else inner_at_volume(y, v) - inner_at_volume(x, v) for x, y in zip(ctrl, runs)] for v in VOLUMES}
            st['origin_depth_change'] = [None if origin(x) is None or origin(y) is None or origin(x)['depth'] is None or origin(y)['depth'] is None
                                         else origin(y)['depth'] - origin(x)['depth'] for x, y in zip(ctrl, runs)]
    if done['pos', 'supply'] and done['te_pump', 'supply']:
        st = stats['te_pump-supply']
        out['M6'] = four(s and ch == 0 for s, ch in zip(st['same_origin'], st['changed']['34.5']))
    if done['pos', 'early'] and done['te_pump', 'early']:
        out['M7'] = four(d is not None and d >= .02 for d in stats['te_pump-early']['open_delay'])
    if done['pos', 'supply'] and done['te_both', 'supply']:
        st = stats['te_both-supply']
        out['M8'] = four(d is not None and d < 0. for d in st['origin_depth_change'])
        out['M10'] = four(g is not None and g >= 3 for g in st['inner_gain_volume']['270'])
    held = [four(n >= MASS for n in stats[f'{a}-{c}']['inner']['34.5']) for a in STAGE2 for c in CLOCKS if done[a, c]]
    if all(done[a, c] for a in STAGE2 for c in CLOCKS):
        out['M9'] = any(held)
    if done['pos', 'supply'] and all(done[a, 'supply'] for a in STAGE2):
        out['M11'] = all(four(ch == 0 for ch in stats[f'{a}-supply']['changed']['34.5']) for a in STAGE2)
    if done['pos', 'early'] and done['te_both', 'early']:
        out['M12'] = three(ch is None or ch > 0 for ch in stats['te_both-early']['changed']['34.5'])
    if all(done['pos', c] for c in CLOCKS) and all(done[a, c] for a in STAGE2 for c in CLOCKS):
        out['M13'] = all(four(abs(x - 1.) <= .01 for x in stats[f'{a}-{c}']['water_ratio']) for a in STAGE2 for c in CLOCKS)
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
             PROTOCOL, VERIFIER, TEST, *[OLD / 'runs' / f'radial_polar-{c}-{k}.json' for c in CLOCKS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), follows='trophectoderm-layer-v2 (stage 2 of the design)',
        forecasts=FORECASTS, clocks=CLOCKS, arms=ARMS, barrier=BARRIER, chassis=CH, mass=MASS, volumes=VOLUMES,
        layer=dict(t_c=tl.T_C, tau_y=tl.TAU_Y, tau=tl.TAU, h=tl.H, r=tl.R_REP, cut=tl.CUT, substeps=tl.SUB),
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


def check_keys(arm, v):
    """The arm's rule is the one applied, every water step was keyed, and the records are complete (no outcome read)."""
    pump, seal = ARMS[arm]
    assert v['pump'] == pump and v['seal'] == seal and v['junction_barrier'] == (BARRIER if seal == 'position' else 1.), arm
    assert v['built'] == v['water_steps'] == len(v['key_trace']) == len(v['lining']) > 0, (arm, 'one keyed network per water step')
    assert all(k['t'] > v['activate'] for k in v['key_trace']), (arm, 'keys only after activation')
    assert all(len(e['cls']) == 2 and set(e['cls']) <= set('TIU') for e in v['lens_events']), (arm, 'event classes')
    assert all(p['pair'] and p['cls'] for p in v['promotions']), (arm, 'promotion records')
    assert any(p['accepted'] for p in v['promotions']), (arm, 'no cavity body')
    for k in v['key_trace']:
        assert k['te'] + k['icm'] + k['un'] == len(at(v['layer_steps'], k['t'])['addresses']), (arm, k['t'], 'class counts')


def cmd_check(workers=1):
    """History 1316 at step 0.5, every arm and clock in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=c, seed=1316) for a in ARMS for c in CLOCKS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['polarity_aligned'] for v in made.values()), 'alignment'
    for (a, c, _), v in made.items():
        check_keys(a, v)
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity'], run['lining']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    fake_old = {(c, k): table[key(dict(arm='pos', clock=c, seed=k))] for c in CLOCKS for k in SEEDS}
    result = score(table, old=fake_old)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert all(old_record(c, k) is not None for c in CLOCKS for k in SEEDS), 'archived chassis runs'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')
    return made


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
