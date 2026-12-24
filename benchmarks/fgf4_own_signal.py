"""The own-signal route of FGF4 placement (fgf4-own-signal-v1).

Protocol: docs/fgf4_own_signal_protocol.md.  Follows fgf4-location-controls-v1 (benchmarks/fgf4_location_controls.py,
imported unchanged): there, giving v1's FGF4 weights to random or reversed cells at the all-cell total re-sorted
NANOG/GATA6 labels, and each changed cell's direction followed its own lineage's secretion.  Here each placement is
split into the part a cell reads of its own extra secretion and the part everyone else reads.

Each cell reads the ligand level of its own extracellular site plus a cavity share, sense @ F.  Within a network step
the geometry is fixed, and the quasi-static level each cell reads is K (s N), with

    K = sense M^-1 route,   M = diag(loss) + l^2 L

built from pocket_body.RoutedNetwork's own matrices (cavity bodies included).  Cell c's local own read is the part of
its own secretion it reads beyond what the average other cell reads of it:

    k_c = K_cc - mean_{i != c} K_ic

Every arm adds a term kappa_c N_c to the level cell c reads, inside the memory gain as the field level is:

    mode    field secretion    added term kappa_c N_c          meaning
    full    s f N              0                               the controls study's arm, run again
    field   s f N              - k_c (f_c - 1) s_c N_c         cell c reads its own extra only as an average other
                                                               cell reads it
    self    s N                + k_c (f_c - 1) s_c N_c         only cell c reads its own extra, locally
    blind   s N                - k_c s_c N_c                   no placement; each cell reads its own secretion only as
                                                               an average other cell reads it

f is the controls study's placed factor (same rules, same salts; exactly 1 before compaction), s the secretion
capacity and N the NANOG concentration.  The local part of the field relaxes far faster than the genes (checked in
tests/test_fgf4_own_signal_study.py), so k is accurate within a step.  No model file is edited: the routed network is
replaced by a subclass for the duration of each network step.  64 cells, GPU energy gradient (declared).
Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import fgf4_location_controls as ctl
from benchmarks import fgf4_source_location as src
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
STUDY = 'fgf4-own-signal-v1'
OUT, CTL = BENCH / STUDY, ctl.OUT
PROTOCOL = ROOT / 'docs/fgf4_own_signal_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-fgf4-own-signal-verify.py'
TEST = ROOT / 'tests/test_fgf4_own_signal_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS, CH, CLOCK = ctl.CLOCKS, ctl.CH, ctl.CLOCK
MODES = ('full', 'field', 'self', 'blind')
ARMS = dict(rad_all=(None, 'full'), rad_blind=(None, 'blind'),
            rad_icmsrc=('icm', 'full'), rad_icm_self=('icm', 'self'), rad_icm_field=('icm', 'field'),
            rad_mirror=('mirror', 'full'), rad_mirror_self=('mirror', 'self'), rad_mirror_field=('mirror', 'field'),
            rad_rand1=('rand1', 'full'), rad_rand1_self=('rand1', 'self'), rad_rand1_field=('rand1', 'field'),
            rad_rand2=('rand2', 'full'), rad_rand2_self=('rand2', 'self'), rad_rand2_field=('rand2', 'field'))
PLACEMENTS = dict(icm='rad_icmsrc', mirror='rad_mirror', rand1='rad_rand1', rand2='rad_rand2')   # placement -> full arm
SPLIT = {p: dict(full=a, self=f'rad_{p}_self', field=f'rad_{p}_field') for p, a in PLACEMENTS.items()}
RANDOM = ('rand1', 'rand2')
REPLAYS = ('rad_all', 'rad_icmsrc', 'rad_mirror', 'rad_rand1', 'rad_rand2')   # the controls study's arms, run again
T32, T44, T64, MID, T_C = tl.T32, tl.T44, tl.T64, tl.MID, tl.T_C
MARKS, T_REC, T_EARLY, T_W = ctl.MARKS, ctl.T_REC, ctl.T_EARLY, ctl.T_W
OWN_KEYS = ('base', 'local', 'self_total', 'kappa', 'added', 'level', 'own_local', 'dev_self', 'dev_total')
FORECASTS = dict(O1=.90, O2=.80, O3=.80, O4=.55, O5=.65, O6=.80, O7=.75, O8=.70, O9=.35, O10=.45, O11=.25)
RULE_SHARE, RULE_MIN = .7, 5                                 # O6, O7: share of changed cells following the sign rule


# ----------------------------------------------------------------------------- the network with an added own-read term
_ACTIVE = []                                                 # the model building a network step (one per process)


def self_coupling(net):
    """(K, k): the quasi-static reading matrix K = sense M^-1 route of a routed network and each cell's local own read
    k_c = K_cc - mean_{i != c} K_ic.  Sites with no loss and no coupling (stranded bodies) are left out."""
    loss = net.capacities * net.bulk_decay + net.receptor.T @ net.uptake
    M = np.diag(loss) + net.length_squared * net.laplacian
    keep = np.abs(M).sum(axis=1) > 0.
    X = np.zeros(net.route.shape)
    X[keep] = np.linalg.solve(M[np.ix_(keep, keep)], net.route[keep])
    K = net.sense @ X
    n, d = net.n, np.diag(K).copy()
    local = d - (K.sum(axis=0) - d) / (n - 1) if n > 1 else np.zeros(n)
    return K, local


class OwnReadNetwork(pb.RoutedNetwork):
    """pocket_body.RoutedNetwork with kappa_c N_c added to the level cell c reads: the genes see
    gain (sense @ F + kappa N) + offset.  With kappa = 0 it runs the parent's code."""

    kappa = None

    def with_route(self, route, sense=None, take=None):
        super().with_route(route, sense, take)
        model = _ACTIVE[-1]
        K, local = self_coupling(self)
        self.kappa = model.own_kappa(local)
        model.own_net = (K, local, self.kappa)
        model.own_built += 1
        return self

    def level(self, F, N):
        return self.reading(F) + self.gain * self.kappa * N

    def rhs(self, amounts):
        if self.kappa is None or not np.any(self.kappa):
            return super().rhs(amounts)
        y = self.concentrations(amounts)
        n = self.n
        N, G, F = y[:n], y[n:2 * n], y[2 * n:]
        genes = self.kinetics.rhs(np.r_[N, G, self.level(F, N)])[:2 * n]
        terms = self.signal_terms(N, np.asarray(amounts)[2 * n:])
        return np.r_[np.tile(self.volumes, 2) * genes,
                     terms['secretion'] - terms['bulk_loss'] - terms['uptake_loss'] + terms['exchange']]

    def jacobian(self, amounts):
        if self.kappa is None or not np.any(self.kappa):
            return super().jacobian(amounts)
        y = self.concentrations(amounts)
        n, tau = self.n, self.parameters['tau_f']
        local = self.kinetics.jacobian(np.r_[y[:2 * n], self.level(y[2 * n:], y[:n])])
        v = np.tile(self.volumes, 2)
        gain = np.broadcast_to(np.asarray(self.gain, float), (n,))
        dread = local[:2 * n, 2 * n:]                         # d genes / d level
        genes = v[:, None] * local[:2 * n, :2 * n] / v[None, :]
        genes[:, :n] += v[:, None] * dread * (gain * self.kappa / self.volumes)[None, :]
        loss = self.capacities * self.bulk_decay + self.receptor.T @ self.uptake
        return np.block([
            [genes, v[:, None] * (dread @ (gain[:, None] * self.sense)) / self.capacities[None, :]],
            [self.route * (self.secretion / self.volumes)[None, :] / tau, np.zeros((self.m, n)),
             -(np.diag(loss) + self.length_squared * self.laplacian) / self.capacities[None, :] / tau]])


class OwnSignalCavity(ctl.ControlCavity):
    """The controls study's ControlCavity with the own-read term of `mode` (full, field, self, blind)."""

    def __init__(self, params, beta=0., inherit=False, k=0., source=None, mode='full', marks=MARKS, until=T_REC):
        if mode not in MODES:
            raise ValueError(f'unknown mode {mode!r}')
        if (mode == 'blind') != (source is None and mode != 'full'):
            raise ValueError(f'mode {mode!r} with source {source!r}')
        super().__init__(params, beta=beta, inherit=inherit, k=k, source=source, marks=marks, until=until)
        self.own_mode, self.own_trace, self.own_built = mode, [], 0
        self.own_factor = self.own_base = self.own_net = None

    def own_kappa(self, local):
        f, s = self.own_factor, self.own_base
        if self.own_mode == 'full':
            return np.zeros(len(local))
        if self.own_mode == 'blind':
            return -local * s
        return (1. if self.own_mode == 'self' else -1.) * local * (f - 1.) * s

    def weighting(self, rates, amounts, vols):
        out = super().weighting(rates, amounts, vols)        # the controls study's rule; sets self.last
        self.own_factor = np.asarray(out[0], float).copy()
        if self.own_mode in ('self', 'blind'):               # the field keeps every cell's own secretion
            return (np.ones(len(self.own_factor)), *out[1:])
        return out

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        self.own_base = np.array(rates, float)[:, 0]
        n0 = np.clip(np.asarray(amounts, float)[:, 0] / np.asarray(vols, float), 0., None)
        before = self.own_built
        _ACTIVE.append(self)
        saved, pb.RoutedNetwork = pb.RoutedNetwork, OwnReadNetwork
        try:
            out = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        finally:
            pb.RoutedNetwork = saved
            _ACTIVE.pop()
        if self.own_built != before + 1:
            raise RuntimeError(('a network step did not build exactly one routed network', t, self.own_built - before))
        stamp = round(t + dt, 8)
        if stamp <= self.record_until + 1e-9:
            K, local, kappa = self.own_net
            f = self.own_factor
            sent = self.own_base * (f if self.own_mode in ('full', 'field') else 1.) * n0
            extra = (f - 1.) * self.own_base * n0
            n1 = np.clip(np.asarray(out[1], float)[:, 0] / np.asarray(vols, float), 0., None)
            self.own_trace.append(dict(t=stamp, addresses=list(self.grn_addresses), base=self.own_base.tolist(),
                                       local=local.tolist(), self_total=np.diag(K).tolist(), kappa=kappa.tolist(),
                                       added=(kappa * n1).tolist(), level=(K @ sent).tolist(),
                                       own_local=(local * sent).tolist(), dev_self=(local * extra).tolist(),
                                       dev_total=(K @ extra).tolist()))
        return out


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def build(job, dt=DT, end=END, marks=MARKS, until=T_REC):
    settings = dict(CLOCKS[CLOCK])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    source, mode = ARMS[job['arm']]
    dev = cs.device()
    return OwnSignalCavity(rm.params(job['seed'], dt=dt, end=end, gradient_device=dev, **settings), beta=CH['beta'],
                           inherit=CH['inherit'], k=CH['k'], source=source, mode=mode, marks=marks, until=until), dev


def simulate(job, dt=DT, marks=MARKS, end=END):
    import torch
    torch.set_num_threads(1)
    model, dev = build(job, dt=dt, end=end, marks=marks)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, marks=MARKS):
    out = ctl.summarize(job, result, model, error, dev, marks=marks)
    rec = {r['t']: r for r in model.own_trace}
    ok = bool(out['steps_aligned'])
    extra = []
    for st in out['step_cells'] if ok else []:
        r = rec.get(round(st['t'], 8))
        if r is None or r['addresses'] != st['addresses']:
            ok = False
            break
        extra.append({k: r[k] for k in OWN_KEYS})
    if ok:
        for st, e in zip(out['step_cells'], extra):
            st.update(e)
    out.update(mode=model.own_mode, own_aligned=bool(ok and extra), own_built=model.own_built)
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
census, nanog_share, changed, label_time, dose, step_at = tl.census, tl.nanog_share, ctl.changed, ctl.label_time, ctl.dose, ctl.step_at


def moves(ctrl, run, t=T64):
    """{address: new label} of the cells whose label differs from the control (None if the addresses differ)."""
    ch = changed(ctrl, run, t)
    return None if ch is None else {addr: y for x, y, addr in ch}


def shared(full, part):
    """(changes of the full arm, of those made the same way by the partial arm); None if a record is missing."""
    if full is None or part is None:
        return None
    return len(full), sum(part.get(a) == y for a, y in full.items())


def order(pairs):
    """(n, mean exposure) towards GATA6 and towards NANOG of (exposure, direction) pairs."""
    g = [e for e, d in pairs if d == 1 and e is not None]
    n = [e for e, d in pairs if d == -1 and e is not None]
    return dict(towards_gata6=dict(n=len(g), mean=float(np.mean(g)) if g else None),
                towards_nanog=dict(n=len(n), mean=float(np.mean(n)) if n else None))


def sign_rule(pairs):
    """(changed cells with an exposure, of those following the sign rule: towards GATA6 iff exposure > 1)."""
    pts = [(e, d) for e, d in pairs if e is not None]
    return len(pts), sum((d == 1 and e > 1.) or (d == -1 and e < 1.) for e, d in pts)


def structure(r, t=T_EARLY):
    """Quasi-static records at step t: median local own-read share of the level (own_local / level), and over cells
    var(dev_self) / var(dev_total) and corr(dev_self, dev_total) (None where undefined)."""
    s = step_at(r, t)
    if s is None or 'level' not in s:
        return None
    own, level = np.array(s['own_local'], float), np.array(s['level'], float)
    ds, dt_ = np.array(s['dev_self'], float), np.array(s['dev_total'], float)
    var = float(np.var(ds) / np.var(dt_)) if np.var(dt_) > 0. else None
    corr = float(np.corrcoef(ds, dt_)[0, 1]) if np.var(ds) > 0. and np.var(dt_) > 0. else None
    return dict(own_share=float(np.median(own / level)), own_share_max=float(np.max(own / level)), self_var=var, self_corr=corr)


def ctl_record(arm, seed):
    p = CTL / 'runs' / f'{arm}-{CLOCK}-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def ok_run(r, arm):
    return bool(oc.finished(r) and oc.clean(r) and r.get('layer_aligned') and r.get('levels_aligned') and r.get('steps_aligned')
                and r.get('own_aligned'))


def score(table, old=None):
    old = old if old is not None else {(a, k): ctl_record(a, k) for a in REPLAYS for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    K = lambda a, k: key(dict(arm=a, clock=CLOCK, seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok_run(table[key(j)], j['arm'])))
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    for a in ARMS:
        if not done[a]:
            continue
        runs = R(a)
        stats[a] = dict(census_64=[census(r, T64) for r in runs], census_end=[census(r, END) for r in runs],
                        label_time_90=[label_time(r) for r in runs], water_end=[oc.water(r, END) for r in runs],
                        built=[r.get('own_built') for r in runs], mismatch=[r.get('mismatch') for r in runs],
                        structure_8=[structure(r) if r.get('own_aligned') else None for r in runs])
    for a in REPLAYS:
        if done[a]:
            stats[a]['replay'] = [ctl.replay_match(r, old.get((a, k))) for r, k in zip(R(a), SEEDS)]
    if done['rad_all']:
        out['O1'] = all(x is True for x in stats['rad_all']['replay'])
    if all(done[PLACEMENTS[p]] for p in RANDOM):
        out['O2'] = all(x is True for p in RANDOM for x in stats[PLACEMENTS[p]]['replay'])
    if not done['rad_all']:
        return finish(out, stats)
    ctrl = R('rad_all')
    for a in ARMS:
        if a == 'rad_all' or not done[a]:
            continue
        runs, st = R(a), stats[a]
        aligned = [bool(c.get('steps_aligned') and r.get('steps_aligned')) for c, r in zip(ctrl, runs)]
        st.update(changed={f'{t:g}': [None if changed(c, r, t) is None else len(changed(c, r, t)) for c, r in zip(ctrl, runs)] for t in MARKS},
                  moves=[moves(c, r) for c, r in zip(ctrl, runs)],
                  dshare=[None if nanog_share(x) is None or nanog_share(y) is None else nanog_share(y) - nanog_share(x)
                          for x, y in zip(stats['rad_all']['census_64'], st['census_64'])],
                  counts_64=[[sum(v == 1 for v in m.values()), sum(v == -1 for v in m.values()), sum(v == 0 for v in m.values())]
                             if m is not None else None for m in [moves(c, r) for c, r in zip(ctrl, runs)]],
                  delay_90=[label_time(r) - label_time(c) if np.isfinite(label_time(c)) or np.isfinite(label_time(r)) else 0.
                            for c, r in zip(ctrl, runs)],
                  parting=[ctl.parting(c, r) for c, r in zip(ctrl, runs)],
                  rms={f'{t:g}': [ctl.rms_deviation(c, r, t) if al else None for c, r, al in zip(ctrl, runs, aligned)] for t in (T_EARLY, T32)},
                  dose=[dose(c, r) if al else None for c, r, al in zip(ctrl, runs, aligned)])
    split = {}
    for p, arms in SPLIT.items():
        if not all(done[a] for a in arms.values()):
            continue
        full = stats[arms['full']]['moves']
        split[p] = {m: [shared(f, x) for f, x in zip(full, stats[arms[m]]['moves'])] for m in ('self', 'field')}
        split[p]['changed'] = {m: [None if x is None else len(x) for x in stats[arms[m]]['moves']] for m in ('full', 'self', 'field')}
    stats['split'] = split
    total = lambda p, m: sum(x for x in split[p]['changed'][m]) if all(x is not None for x in split[p]['changed'][m]) else None
    if all(p in split for p in RANDOM):
        runs_changed = [x > 0 for p in RANDOM for x in split[p]['changed']['self'] if x is not None]
        out['O3'] = sum(runs_changed) >= 4 and all(x is not None for p in RANDOM for x in split[p]['changed']['self'])
        pairs = [s for p in RANDOM for s in split[p]['self']]
        if all(s is not None for s in pairs):
            n_full, n_same = sum(s[0] for s in pairs), sum(s[1] for s in pairs)
            stats['random_self_reproduced'] = dict(full=n_full, same=n_same, share=n_same / n_full if n_full else None)
            out['O4'] = bool(n_full and n_same / n_full >= .6)
        else:
            out['O4'] = False
        f_full = [total(p, 'full') for p in RANDOM]
        f_field = [total(p, 'field') for p in RANDOM]
        if any(x is None for x in f_full + f_field):
            out['O5'] = False
        else:
            stats['random_totals'] = dict(full=sum(f_full), field=sum(f_field), self=sum(total(p, 'self') or 0 for p in RANDOM))
            out['O5'] = sum(f_field) < sum(f_full)
    for m, item, group in (('self', 'O6', tuple(PLACEMENTS)), ('field', 'O7', RANDOM)):
        if not all(p in split for p in group):
            continue
        arms_m = [SPLIT[p][m] for p in group]
        missing = sum(d is None for a in arms_m for d in stats[a]['dose'])
        pairs = [pr for a in arms_m for d in stats[a]['dose'] for pr in (d or [])]
        n, follow = sign_rule(pairs)
        stats[f'{m}_order'] = dict(order(pairs), missing=missing, cells=n, follow=follow, share=follow / n if n else None)
        if missing:
            out[item] = False
        elif m == 'self':
            out[item] = n >= RULE_MIN and follow / n >= RULE_SHARE
        else:
            out[item] = n < RULE_MIN or follow / n < RULE_SHARE
    for a, item in (('rad_icm_self', 'O8'), ('rad_icm_field', 'O11')):
        if done[a]:
            ds = stats[a]['dshare']
            out[item] = all(d is not None for d in ds) and float(np.mean(ds)) < 0. and sum(d < 0. for d in ds) >= 2
    if done['rad_blind']:
        ch = stats['rad_blind']['changed']['18.625']
        out['O9'] = sum(x is not None and x > 0 for x in ch) >= 3
        cnt = stats['rad_blind']['counts_64']
        if any(c is None for c in cnt):
            out['O10'] = False
        else:
            to_n, to_g = sum(c[0] for c in cnt), sum(c[1] for c in cnt)
            stats['blind_moves'] = dict(to_nanog=to_n, to_gata6=to_g, to_unlabelled=sum(c[2] for c in cnt))
            out['O10'] = to_n > to_g
    return finish(out, stats)


def finish(out, stats):
    scored = {k: v for k, v in out.items() if v is not None}
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == bool(v) for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(ctl.__file__), Path(src.__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__),
             Path(pc.__file__), Path(ic.__file__), Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__),
             ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             PROTOCOL, VERIFIER, TEST, *[CTL / 'runs' / f'{a}-{CLOCK}-{k}.json' for a in REPLAYS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), follows=ctl.STUDY + ' (own read versus field read)',
        forecasts=FORECASTS, clock=CLOCKS[CLOCK], arms=ARMS, salts=ctl.SALT, chassis=CH, exposure_window=[T_C, T_W],
        record_until=T_REC, reference=rm.SETTINGS, jobs=len(jobs()), pins=pins()), indent=1))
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
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5, marks=CHECK_MARKS), marks=CHECK_MARKS)))


def check_terms(arm, v):
    """The added term follows the arm's rule at every recorded step and the placement is the controls study's
    (no outcome is read)."""
    source, mode = ARMS[arm]
    ctl_arm = next(a for a, s in ctl.ARMS.items() if s == source)
    ctl.check_rules(ctl_arm, v)
    for st in v['step_cells']:
        f, s, k, kap = (np.array(st[x], float) for x in ('factor', 'base', 'local', 'kappa'))
        want = dict(full=0. * k, field=-k * (f - 1.) * s, self=k * (f - 1.) * s, blind=-k * s)[mode]
        assert np.allclose(kap, want, rtol=1e-12, atol=0.), (arm, st['t'], 'added term')
        assert len(st['addresses']) < 2 or np.all(k > 0.), (arm, st['t'], 'local own read not positive')


def cmd_check(workers=1):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['levels_aligned'] and v['steps_aligned'] and v['own_aligned']
               for v in made.values()), 'alignment'
    assert all(v['own_built'] == len(v['history']) for v in made.values()), 'one routed network per step'
    assert all((v['fgf_steps'] > 0) == (ARMS[a][0] is not None) for (a, c, _), v in made.items()), 'the source rule'
    assert all(len(v['step_cells']) == sum(h['t'] <= T_REC + 1e-9 for h in v['history']) for v in made.values()), 'step records'
    for (a, c, _), v in made.items():
        check_terms(a, v)
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity'], run['fgf_history'], run['levels']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    fake_old = {(a, k): table[key(dict(arm=a, clock=CLOCK, seed=k))] for a in REPLAYS for k in SEEDS}
    result = score(table, old=fake_old)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert all(ctl_record(a, k) is not None for a in REPLAYS for k in SEEDS), 'controls-study records'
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
