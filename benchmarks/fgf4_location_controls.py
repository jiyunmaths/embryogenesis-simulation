"""FGF4 location controls (fgf4-location-controls-v1).

Protocol: docs/fgf4_location_controls_protocol.md.  Follows fgf4-source-location-v1 (benchmarks/fgf4_source_location.py,
imported unchanged): there, FGF4 weighted by R(u) at the all-cell total re-sorted NANOG/GATA6 labels in three of five
radial-chassis histories.  Here the same weights go to other cells.

At each network step every source arm computes v1's weights w = R(u) from its own cells, gives those values to cells
by a placement rule, and rescales to the all-cell total exactly as v1 does:

    factor_i = w_placed(i) * S / S_placed,   S = sum s N,   S_placed = sum s N w_placed

    arm          FGF4 secretion (radial chassis, late clock)
    rad_all      every cell (v1's control, run again)
    rad_icmsrc   v1's rule, w = R(u), unchanged (v1's arm, run again)
    rad_mirror   v1's weights in reverse order: the highest u gets the largest weight
    rad_tesrc    the TE-only rule w = R(v)
    rad_rand1    v1's weights in a fixed random order (BLAKE2b key of salt and address; lowest key, largest weight)
    rad_rand2    the same, second salt

While every weight is 1 (before compaction) the factor is exactly 1.  Per-step per-cell records (address, label,
factor, sensed level, the u and v the rule read) are kept to 64 cells.  No model file is edited.  64 cells, GPU energy
gradient (declared).  Commands: check, register, run, score.
"""
import argparse, hashlib, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import fgf4_source_location as src
from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import pump_capacity as pc
from benchmarks import inner_cells as ic
from benchmarks import polar_inheritance as pi
from benchmarks import oriented_division as od
from benchmarks import trophectoderm_layer as tl
from benchmarks import blastocyst_dividing_zygote_cavitation as ref
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'fgf4-location-controls-v1'
OUT, V1 = BENCH / STUDY, BENCH / src.STUDY
PROTOCOL = ROOT / 'docs/fgf4_location_controls_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-12-claude-fgf4-location-controls-verify.py'
TEST = ROOT / 'tests/test_fgf4_location_controls_study.py'
SEEDS, DT, END = oc.SEEDS, oc.DT, oc.END
CLOCKS, CHASSIS = pc.VARIANTS, tl.CHASSIS
CH = CHASSIS['rad']
CLOCK = CH['clock']
ARMS = dict(rad_all=None, rad_icmsrc='icm', rad_mirror='mirror', rad_tesrc='te', rad_rand1='rand1', rad_rand2='rand2')
SOURCES = (None, 'icm', 'mirror', 'te', 'rand1', 'rand2')
SALT = dict(rand1=STUDY + '/rand1', rand2=STUDY + '/rand2')
RANDOM = ('rad_rand1', 'rad_rand2')
V1_ARMS = ('rad_all', 'rad_icmsrc')
T32, T44, T64, MID, T_C = tl.T32, tl.T44, tl.T64, tl.MID, tl.T_C
MARKS = src.MARKS
T_W = 10.                                                    # lineage exposure over T_C < t <= T_W
T_REC = T64                                                  # per-step per-cell records up to 64 cells
T_EARLY = 8.                                                 # before v1's label counts parted (8.4-9.75)
GATE = src.GATE
FORECASTS = dict(C1=.90, C2=.92, C3=.80, C4=.60, C5=.70, C6=.60, C7=.45, C8=.70, C9=.55, C10=.60)


def rank_key(address, salt):
    """A fixed random key per cell: 64 bits of BLAKE2b of the salt and the cell's address."""
    return int.from_bytes(hashlib.blake2b(f'{salt}|{address}'.encode(), digest_size=8).digest(), 'big')


def place(w, order):
    """The values of w, largest first, given to the cells in `order`."""
    out = np.empty_like(w)
    out[np.asarray(order, int)] = np.sort(w)[::-1]
    return out


class ControlCavity(src.SourceCavity):
    """v1's SourceCavity with placement rules for v1's weights; 'icm' and None run v1's own code."""

    def __init__(self, params, beta=0., inherit=False, k=0., source=None, marks=MARKS, until=T_REC):
        if source not in SOURCES:
            raise ValueError(f'unknown FGF4 source {source!r}')
        super().__init__(params, beta=beta, inherit=inherit, k=k, source=None, marks=marks)
        self.source, self.record_until, self.step_trace, self.last = source, until, [], None   # not 'record': a model method

    def placed(self, u, v):
        """Weights before scaling for the new rules."""
        if self.source == 'te':
            return tl.rep(v)
        w = tl.rep(u)
        if self.source == 'mirror':
            return place(w, np.argsort(-u, kind='stable'))
        keys = [rank_key(a, SALT[self.source]) for a in self.grn_addresses]
        return place(w, sorted(range(len(keys)), key=keys.__getitem__))

    def weighting(self, rates, amounts, vols):
        u = np.array([self.layer[a][1] for a in self.grn_addresses], float)
        v = np.array([self.layer[a][2] for a in self.grn_addresses], float)
        if self.source in (None, 'icm'):
            out = super().weighting(rates, amounts, vols)    # v1's rule and records, unchanged
        else:
            s = np.asarray(rates, float)[:, 0]
            n0 = np.clip(np.asarray(amounts, float)[:, 0] / np.asarray(vols, float), 0., None)
            w = self.placed(u, v)
            total, own = float(s @ n0), float((s * n0) @ w)
            scale = 1. if np.all(w == 1.) else (total / own if own > 0. else 1.)
            out = w * scale, scale, (own / total if total > 0. else None), total
        self.last = (np.asarray(out[0], float), u, v)
        return out

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        out = super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        stamp = round(t + dt, 8)
        if stamp <= self.record_until + 1e-9:
            factor, u, v = self.last
            self.step_trace.append(dict(t=stamp, addresses=list(self.grn_addresses), factor=factor.tolist(), u=u.tolist(), v=v.tolist()))
        return out


# ----------------------------------------------------------------------------- runs
def jobs():
    return [dict(arm=a, clock=CLOCK, seed=k) for a in ARMS for k in SEEDS]


key, name = ic.key, ic.name


def simulate(job, dt=DT, marks=MARKS, end=END):
    import torch
    torch.set_num_threads(1)
    settings = dict(CLOCKS[CLOCK])
    if dt != DT and 'activate' in settings:
        settings['activate'] = round(settings['activate'] / dt) * dt
    dev = cs.device()
    model = ControlCavity(rm.params(job['seed'], dt=dt, end=end, gradient_device=dev, **settings), beta=CH['beta'], inherit=CH['inherit'],
                          k=CH['k'], source=ARMS[job['arm']], marks=marks)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


LABEL = {1: 'N', -1: 'G', 0: '.'}


def summarize(job, result, model, error, dev, marks=MARKS):
    out = src.summarize(job, result, model, error, dev, marks=marks)
    snaps = result['snapshots'] if result else model.snapshots
    raw = {round(r['t'], 8): r for r in getattr(model, 'raw_trace', [])}
    rec = {r['t']: r for r in model.step_trace}
    steps, ok = [], bool(out['levels_aligned'])
    for s in snaps if ok else []:
        t = round(s['t'], 8)
        if t > model.record_until + 1e-9:
            break
        f, r = rec.get(t), raw.get(t)
        if f is None or r is None or f['addresses'] != list(s['addresses']) or r['addresses'] != list(s['addresses']):
            ok = False
            break
        steps.append(dict(t=s['t'], addresses=list(s['addresses']), labels=''.join(LABEL[int(x)] for x in s['labels']),
                          factor=f['factor'], sensed=np.asarray(r['raw'], float).tolist(), u=f['u'], v=f['v']))
    out.update(source=model.source, step_cells=steps if ok else [], steps_aligned=bool(ok and steps))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
census, nanog_share, at = tl.census, tl.nanog_share, tl.at
ORDER = {'N': 1, '.': 0, 'G': -1}


def changed(ctrl, run, t=T64):
    """(control label, arm label, address) of every cell whose label differs; None if the addresses differ."""
    a, b = at(ctrl, t), at(run, t)
    if a['addresses'] != b['addresses']:
        return None
    return [(x, y, addr) for addr, x, y in zip(a['addresses'], a['labels'], b['labels']) if x != y]


def label_time(r, share=.9):
    """First step with at least `share` of cells labelled (inf if never)."""
    return next((h['t'] for h in r['history'] if h['counts'][0] + h['counts'][1] >= share * sum(h['counts'])), float('inf'))


def parting(ctrl, run):
    """First step at which the label counts differ from the control (None if never)."""
    return next((a['t'] for a, b in zip(ctrl['history'], run['history']) if a['counts'] != b['counts']), None)


def exposure(r, address, lo=T_C, hi=T_W):
    """Mean applied factor over lo < t <= hi of the cell or the ancestor it descends from at each step."""
    vals = []
    for st in r['step_cells']:
        if lo < st['t'] <= hi + 1e-9:
            i = next(j for j, b in enumerate(st['addresses']) if address.startswith(b))
            vals.append(st['factor'][i])
    return float(np.mean(vals)) if vals else None


def dose(ctrl, run):
    """Changed cells at 64 cells: (lineage exposure, +1 towards GATA6 / -1 towards NANOG)."""
    ch = changed(ctrl, run)
    return None if ch is None else [(exposure(run, addr), 1 if y < x else -1) for x, y, addr in ch]


def step_at(r, t):
    return next((s for s in r['step_cells'] if abs(s['t'] - t) < 1e-9), None)


def rms_deviation(ctrl, run, t):
    """Root-mean-square per-cell relative deviation of the sensed level from the control at step t."""
    a, b = step_at(ctrl, t), step_at(run, t)
    if a is None or b is None or a['addresses'] != b['addresses']:
        return None
    x, y = np.array(a['sensed'], float), np.array(b['sensed'], float)
    return float(np.sqrt(np.mean((y / x - 1.)**2)))


def ranks(x):
    out = np.empty(len(x))
    out[np.argsort(x, kind='stable')] = np.arange(len(x))
    return out


def placement_rho(r, t=T32):
    """Rank correlation between the applied factor and u at step t (None if either is constant)."""
    s = step_at(r, t)
    if s is None:
        return None
    f, u = np.array(s['factor'], float), np.array(s['u'], float)
    if np.ptp(f) == 0. or np.ptp(u) == 0.:
        return None
    return float(np.corrcoef(ranks(f), ranks(u))[0, 1])


def ratio(h):
    return h['icm'] / h['te'] if h and h['icm'] is not None and h['te'] else None


def replay_match(r, old):
    """Every category equal to v1's run: per step the addresses, inner flags, classes and label counts; at every mark
    the labels (None if a record is missing)."""
    if old is None or not r.get('layer_steps') or not old.get('layer_steps'):
        return None
    if len(r['layer_steps']) != len(old['layer_steps']) or len(r['history']) != len(old['history']):
        return False
    for a, b in zip(r['layer_steps'], old['layer_steps']):
        if abs(a['t'] - b['t']) > 1e-9 or a['addresses'] != b['addresses'] or a['inner'] != b['inner'] or a['cls'] != b['cls']:
            return False
    if any(a['counts'] != b['counts'] for a, b in zip(r['history'], old['history'])):
        return False
    for t in MARKS:
        a = next((c for c in r['layer_cells'] if abs(c['t'] - t) < 1e-9), None)
        b = next((c for c in old['layer_cells'] if abs(c['t'] - t) < 1e-9), None)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels']:
            return False
    return True


def v1_record(arm, seed):
    p = V1 / 'runs' / f'{arm}-{CLOCK}-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def score(table, old=None):
    old = old if old is not None else {(a, k): v1_record(a, k) for a in V1_ARMS for k in SEEDS}
    out, stats = dict.fromkeys(FORECASTS), {}
    ok = lambda r: (oc.finished(r) and oc.clean(r) and r.get('layer_aligned') and r.get('levels_aligned') and r.get('steps_aligned'))
    K = lambda a, k: key(dict(arm=a, clock=CLOCK, seed=k))
    done = {a: all(oc.finished(table.get(K(a, k))) for k in SEEDS) for a in ARMS}
    stats.update(total=len(jobs()), finished=sum(oc.finished(r) for r in table.values()),
                 unfinished=sorted(name(j) for j in jobs() if not oc.finished(table.get(key(j)))),
                 unclean=sorted(name(j) for j in jobs() if oc.finished(table.get(key(j))) and not ok(table[key(j)])))
    out['C1'] = all(ok(table.get(key(j))) for j in jobs())
    R = lambda a: [table[K(a, k)] for k in SEEDS]
    for a in ARMS:
        if not done[a]:
            continue
        runs = R(a)
        stats[a] = dict(census_64=[census(r, T64) for r in runs], census_end=[census(r, END) for r in runs],
                        label_time_90=[label_time(r) for r in runs], water_end=[oc.water(r, END) for r in runs],
                        fgf_steps=[r['fgf_steps'] for r in runs], mismatch=[r.get('mismatch') for r in runs],
                        window_scale=[r.get('window_scale') for r in runs],
                        placement_rho_32=[placement_rho(r) if r.get('steps_aligned') else None for r in runs])
        if ARMS[a] is not None:
            stats[a]['gate'] = all(m is not None and m['p99'] <= GATE for m in stats[a]['mismatch'])
    for a in V1_ARMS:
        if done[a]:
            stats[a]['replay'] = [replay_match(r, old.get((a, k))) for r, k in zip(R(a), SEEDS)]
    if done['rad_all']:
        out['C2'] = all(x is True for x in stats['rad_all']['replay'])
    if done['rad_icmsrc']:
        out['C3'] = all(x is True for x in stats['rad_icmsrc']['replay'])
    if not done['rad_all']:
        return finish(out, stats)
    ctrl = R('rad_all')
    for a in ARMS:
        if a == 'rad_all' or not done[a]:
            continue
        runs, st = R(a), stats[a]
        aligned = [c.get('steps_aligned') and r.get('steps_aligned') for c, r in zip(ctrl, runs)]
        share = lambda c: nanog_share(c)
        st.update(changed={f'{t:g}': [None if changed(c, r, t) is None else len(changed(c, r, t)) for c, r in zip(ctrl, runs)] for t in MARKS},
                  distance_64=[abs(y['icm_nanog'] - x['icm_nanog']) + abs(y['icm_gata6'] - x['icm_gata6'])
                               for x, y in zip(stats['rad_all']['census_64'], st['census_64'])],
                  dshare=[None if share(x) is None or share(y) is None else share(y) - share(x)
                          for x, y in zip(stats['rad_all']['census_64'], st['census_64'])],
                  delay_90=[label_time(r) - label_time(c) if np.isfinite(label_time(c)) or np.isfinite(label_time(r)) else 0.
                            for c, r in zip(ctrl, runs)],
                  parting=[parting(c, r) for c, r in zip(ctrl, runs)],
                  enrichment={f'{t:g}': [ratio(src.at_history(r, t)) / ratio(src.at_history(c, t))
                                         if c.get('levels_aligned') and r.get('levels_aligned') and ratio(src.at_history(c, t))
                                         and ratio(src.at_history(r, t)) is not None else None for c, r in zip(ctrl, runs)]
                              for t in (T32, T44)},
                  rms={f'{t:g}': [rms_deviation(c, r, t) if al else None for c, r, al in zip(ctrl, runs, aligned)] for t in (T_EARLY, T32)},
                  dose=[dose(c, r) if al else None for c, r, al in zip(ctrl, runs, aligned)])
    n_changed = lambda a: [x for x in stats[a]['changed']['18.625']] if a in stats and 'changed' in stats[a] else None
    if all(done[a] for a in RANDOM):
        flags = [x is not None and x > 0 for a in RANDOM for x in n_changed(a)]
        stats['random_changed_runs'] = sum(flags)
        out['C4'] = sum(flags) >= 4
        later = [d > 0 for a in RANDOM for d in stats[a]['delay_90']]
        stats['random_later_runs'] = sum(later)
        out['C10'] = sum(later) >= 6
        pooled = [p for a in RANDOM for runs in stats[a]['dose'] for p in (runs or [])]
        g = [e for e, d in pooled if d == 1 and e is not None]
        n = [e for e, d in pooled if d == -1 and e is not None]
        stats['random_dose'] = dict(towards_gata6=dict(n=len(g), mean=float(np.mean(g)) if g else None),
                                    towards_nanog=dict(n=len(n), mean=float(np.mean(n)) if n else None),
                                    missing=sum(runs is None for a in RANDOM for runs in stats[a]['dose']))
        out['C9'] = bool(g and n and np.mean(g) > np.mean(n) and stats['random_dose']['missing'] == 0)
        if done['rad_icmsrc']:
            ds = [d for a in RANDOM for d in stats[a]['dshare']]
            di = stats['rad_icmsrc']['dshare']
            if any(d is None for d in ds + di):
                out['C8'] = False
            else:
                stats['mean_dshare'] = dict(random=float(np.mean(ds)), icmsrc=float(np.mean(di)))
                out['C8'] = abs(np.mean(ds)) < abs(np.mean(di))
    if done['rad_mirror']:
        out['C5'] = sum(x is not None and x > 0 for x in n_changed('rad_mirror')) >= 2
    for a, item in (('rad_mirror', 'C6'), ('rad_tesrc', 'C7')):
        if done[a]:
            ds = stats[a]['dshare']
            out[item] = sum(d is not None and d > 0 for d in ds) > sum(d is None or d < 0 for d in ds)
    return finish(out, stats)


def finish(out, stats):
    scored = {k: v for k, v in out.items() if v is not None}
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == bool(v) for k, v in scored.items()))


def pins():
    files = [Path(__file__), Path(src.__file__), Path(tl.__file__), tl.DESIGN, Path(oc.__file__), Path(cs.__file__), Path(pc.__file__),
             Path(ic.__file__), Path(pi.__file__), Path(od.__file__), Path(rm.__file__), Path(ref.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py', PROTOCOL, VERIFIER, TEST,
             *[V1 / 'runs' / f'{a}-{CLOCK}-{k}.json' for a in V1_ARMS for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), follows=src.STUDY + ' (location versus any redistribution)',
        forecasts=FORECASTS, clock=CLOCKS[CLOCK], arms=ARMS, salts=SALT, chassis=CH, gate=GATE, exposure_window=[T_C, T_W],
        record_until=T_REC, layer=dict(t_c=tl.T_C, tau_y=tl.TAU_Y, tau=tl.TAU, h=tl.H, r=tl.R_REP, cut=tl.CUT, substeps=tl.SUB),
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
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5, marks=CHECK_MARKS), marks=CHECK_MARKS)))


def check_rules(arm, v):
    """The placement rule holds at every recorded step (no outcome is read)."""
    rows = {round(h['t'], 8): h for h in v['fgf_history']}
    for st in v['step_cells']:
        f, u, w = np.array(st['factor'], float), np.array(st['u'], float), None
        scale = rows[round(st['t'], 8)]['scale']
        if st['t'] <= T_C + 1e-9:
            assert np.all(f == 1.), (arm, st['t'], 'factor before compaction')
            continue
        rule = ARMS[arm]
        if rule is None:
            assert np.all(f == 1.), (arm, 'control factor')
            continue
        if rule == 'icm':
            w = tl.rep(u)
        elif rule == 'te':
            w = tl.rep(np.array(st['v'], float))
        if w is not None:
            assert np.allclose(f, w * scale, rtol=1e-12, atol=0.), (arm, st['t'], 'cell-wise rule')
        else:
            assert np.allclose(np.sort(f), np.sort(tl.rep(u)) * scale, rtol=1e-12, atol=0.), (arm, st['t'], 'same weights')
            if rule == 'mirror':
                assert np.all(np.diff(f[np.argsort(-u, kind='stable')]) <= 0.), (arm, st['t'], 'reverse order')
            else:
                keys = [rank_key(a, SALT[rule]) for a in st['addresses']]
                assert np.all(np.diff(f[sorted(range(len(keys)), key=keys.__getitem__)]) <= 0.), (arm, st['t'], 'key order')


def cmd_check(workers=1):
    """History 1316 at step 0.5, every arm in full, on the GPU, through summary and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        made = dict(pool.map(check_one, [dict(arm=a, clock=CLOCK, seed=1316) for a in ARMS]))
    for (a, c, _), v in made.items():
        print(a, c, 'finished on ' + v['device'] if 'error' not in v else 'FAILED at t = %s: %s' % (v['reached'], v['error'][:300]))
    assert all('error' not in v and v['layer_aligned'] and v['levels_aligned'] and v['steps_aligned'] for v in made.values()), 'alignment'
    assert all((v['fgf_steps'] > 0) == (ARMS[a] is not None) for (a, c, _), v in made.items()), 'the source rule'
    assert all(len(v['levels']) == len(CHECK_MARKS) and len(v['fgf_history']) == len(v['history']) for v in made.values()), 'records'
    assert all(len(v['step_cells']) == sum(h['t'] <= T_REC + 1e-9 for h in v['history']) for v in made.values()), 'step records'
    assert all(v['mismatch'] is not None and v['window_scale'] is not None for v in made.values()), 'matching records'
    for (a, c, _), v in made.items():
        check_rules(a, v)
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(made[j['arm'], j['clock'], 1316]))
        for rows in (run['cells'], run['history'], run['layer_cells'], run['cavity'], run['fgf_history'], run['levels']):
            for c in list(rows):
                for coarse, fine in zip(CHECK_MARKS, MARKS):
                    if abs(c['t'] - coarse) < 1e-9 and coarse != fine:
                        rows.append(dict(c, t=fine))
        table[key(j)] = run
    fake_old = {(a, k): table[key(dict(arm=a, clock=CLOCK, seed=k))] for a in V1_ARMS for k in SEEDS}
    result = score(table, old=fake_old)
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    assert all(v1_record(a, k) is not None for a in V1_ARMS for k in SEEDS), 'v1 records'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--workers', type=int, default=1)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.workers)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
