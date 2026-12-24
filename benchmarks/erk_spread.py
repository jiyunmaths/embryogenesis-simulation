"""Does the measured cell-to-cell spread in signal reading rescue the heterozygotes? (erk-spread-v1)

Protocol: docs/erk_spread_protocol.md.  The configuration is the frozen one (coupled-lead-confirmation-v1's control at
the converged step 0.0625).  One term is added, with both values taken from a measurement the model was never fitted
to (Simon et al. 2020, live ERK reporter, 13 embryos at 32-64 cells; reviews/2026-12-18-claude-erk-spread.md):

    each cell reads  gain * (1 + s_i(t)) * (weighted ligand level) + offset
    s_i is an Ornstein-Uhlenbeck process, standard deviation SPREAD_SD = 0.17, correlation time SPREAD_TIME = 3.9
    model units (6.2 h); s = 0 at the zygote; a daughter starts at its mother's value; one standard normal deviate per
    cell and network step, fixed by (history, time, address), so every arm of a history sees the same values.

Arms (histories 1501-1505):  spread_control (no dose change), spread_fgf4_half (secretion x 0.5),
spread_gata6_half (GATA6 production x 0.5).  The dose changes are those of half-dose-v1 (benchmarks/half_dose.py,
imported, not edited).  References read and never rerun: the frozen controls registered by half-dose-v1.
Commands: check, register, run, score.
"""
import argparse, json, math, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import explore_retention as x
from benchmarks import half_dose as hd
from embryo import lens_hydraulics as lens

base, ROOT, BENCH = clc.base, clc.ROOT, clc.BENCH
STUDY = 'erk-spread-v1'
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/erk_spread_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-18-claude-erk-spread-verify.py'
TEST = ROOT / 'tests/test_erk_spread_study.py'
SEEDS, CHECK_SEED, STEP, END = clc.SEEDS, 1316, hd.STEP, clc.END
SPREAD_SD, SPREAD_TIME, FLOOR = .17, 3.9, .05          # measured SD and memory; 1 + s is held at or above FLOOR
ARMS = dict(spread_control=dict(), spread_fgf4_half=dict(fgf4_dose=.5), spread_gata6_half=dict(gata6_dose=.5))
CONTROL = {k: v[1] for k, v in hd.CONTROL.items()}     # the frozen controls (no spread), by history
T = dict(kept=.25, band=(.25, .85), rise=.05, same=.10, min_histories=4, min_cells=3, stage=10., embryo64=(17., 35., 48.),
         settle=1., auc=.80, window=(12., 16.), strict=4., water=(335., 525.), side=-.9, early=50.)
FORECASTS = dict(S1=.80, S2=.55, S3=.50, S4=.90, S5=.65, S6=.55, S7=.85, S8=.25, S9=.45, S10=.30, S11=.60, S12=.80, S13=.08)


# ----------------------------------------------------------------------------- the spread term
def deviate(seed, t, address):
    """The standard normal deviate for one cell and one network step (fixed by history, step start and address)."""
    return lens.seed_deviate(f'erk|{seed}|{t:.6f}', (address, ''))


def inherited(held, address):
    """A cell's current value, or its nearest ancestor's (a daughter starts at its mother's value); 0 at the zygote."""
    for i in range(len(address), -1, -1):
        if address[:i] in held:
            return held[address[:i]]
    return 0.


def advance(held, addresses, seed, t, dt, sd, tau):
    """One Ornstein-Uhlenbeck step over [t, t + dt] for the cells present; returns the values and the updated store."""
    a = math.exp(-dt / tau)
    b = sd * math.sqrt(1. - a * a)
    values = [a * inherited(held, u) + b * deviate(seed, t, u) for u in addresses]
    return np.array(values), dict(held, **dict(zip(addresses, values)))


class SpreadCavity(hd.DoseCavity):
    """The half-dose model class with the measured spread in each cell's signal reading (spread_sd 0 = unchanged)."""
    made = []

    def __init__(self, params, beta=0., inherit=False, spread_sd=0., spread_time=1., **opt):
        super().__init__(params, beta=beta, inherit=inherit, **opt)
        self.spread_sd, self.spread_time = float(spread_sd), float(spread_time)
        self.sp_held, self.sp_now, self.sp_trace = {}, None, {}
        self.sp_calls = self.sp_applied = 0
        SpreadCavity.made.append(self)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        self.sp_calls += 1
        if self.spread_sd:
            self.sp_now, self.sp_held = advance(self.sp_held, list(self.grn_addresses), self.p.seed, t, dt,
                                                self.spread_sd, self.spread_time)
            self.sp_trace[round(float(t + dt), 8)] = dict(zip(self.grn_addresses, self.sp_now.tolist()))
        return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)

    def treatment(self, t):
        given = super().treatment(t)
        if not self.spread_sd:
            return given
        gain, offset = given or (1., 0.)
        self.sp_applied += 1
        return gain * np.maximum(1. + self.sp_now, FLOOR), offset


# ----------------------------------------------------------------------------- runs
def options(arm):
    return dict(clc.options('control'), dt=STEP, spread_sd=SPREAD_SD, spread_time=SPREAD_TIME, **ARMS[arm])


def jobs():
    """The control and half-Fgf4 runs of every history first (the primary comparison), then the half-Gata6 runs."""
    return ([dict(arm=a, seed=k) for k in SEEDS for a in ('spread_control', 'spread_fgf4_half')]
            + [dict(arm='spread_gata6_half', seed=k) for k in SEEDS])


name = lambda j: f"{j['arm']}-{j['seed']}"


def task(job, end=END, folder=None, opt=None):
    """One run through the screen's own `run_one` with the spread class; the dose record, the spread record and each
    cell's spread value at every saved step are added to the saved file."""
    x.ExploreCavity, x.OUT = SpreadCavity, (Path(folder) if folder else OUT)       # in this process only
    SpreadCavity.made.clear()
    out = x.run_one(dict(batch='runs', arm=job['arm'], seed=job['seed'], end=end, opt=opt or options(job['arm']), max_wall=None))
    model, path = SpreadCavity.made[-1], x.OUT / 'runs' / f"{name(job)}.json"
    r = json.loads(path.read_text())
    for row in r['rows']:
        held = model.sp_trace.get(round(float(row['t']), 8))
        if held is not None:
            row['sp'] = [round(held[a], 5) if a in held else None for a in row['addresses']]
    r['dose'] = dict(fgf4=model.fgf4_dose, gata6=model.gata6_dose, calls=model.hd_calls, intervals=model.hd_intervals)
    r['spread'] = dict(sd=model.spread_sd, time=model.spread_time, calls=model.sp_calls, applied=model.sp_applied)
    path.write_text(json.dumps(r))
    return out


def load_reference():
    return {k: json.loads(p.read_text()) for k, p in reference_files().items()}


def reference_files():
    return {k: hd.FOLDER['confirmation' if k in (1501, 1502) else 'convergence'] / f'{tag}.json' for k, tag in CONTROL.items()}


def reference_hashes():
    return {str(k): base.sha256(p) for k, p in reference_files().items()}


# ----------------------------------------------------------------------------- readings and scoring
def clean(r, arm):
    """The half-dose study's clean rule for the arm's dose, and the spread applied at every network step."""
    if not hd.clean(r, None):
        return False
    d, s = r.get('dose') or {}, r.get('spread') or {}
    want = dict(dict(fgf4_dose=1., gata6_dose=1.), **ARMS[arm])
    dose_ok = (d.get('fgf4') == want['fgf4_dose'] and d.get('gata6') == want['gata6_dose'] and d.get('calls', 0) > 0
               and d.get('intervals') == (d['calls'] if want['gata6_dose'] != 1. else 0))
    return (dose_ok and s.get('sd') == SPREAD_SD and s.get('time') == SPREAD_TIME and s.get('calls') == d.get('calls')
            and s.get('applied') == s.get('calls') and all(row.get('sp') is not None for row in r['rows']))


def share_time(r, sign, fraction):
    """First time from 32 cells at which the ICM-class share carrying `sign` reaches `fraction` of its final value."""
    last = r['rows'][-1]
    m = clc.icm(last)
    final = int((np.array(last['labels'])[m] == sign).sum())
    if final < T['min_cells'] or not m.sum():
        return None
    goal = fraction * final / m.sum()
    for w in r['rows']:
        if w['n'] >= 32:
            m = clc.icm(w)
            if m.sum() and (np.array(w['labels'])[m] == sign).mean() >= goal:
                return float(w['t'])
    return None


def early_spread(r):
    """Each final ICM-class cell's mean spread value over the window (its own or its ancestor's), with its end label."""
    last = r['rows'][-1]
    out = []
    rows = [w for w in r['rows'] if T['window'][0] <= w['t'] < T['window'][1] and w.get('sp')]
    for i, (a, c, l) in enumerate(zip(last['addresses'], last['cls'], last['labels'])):
        if c != 'I' or l == 0:
            continue
        vals = []
        for w in rows:
            for b, v in zip(w['addresses'], w['sp']):
                if a.startswith(b) and v is not None:
                    vals.append(v)
                    break
        if vals:
            out.append((l, float(np.mean(vals))))
    return out


def auc(pairs):
    pre = np.array([v for l, v in pairs if l == -1]); epi = np.array([v for l, v in pairs if l == 1])
    if not len(pre) or not len(epi):
        return None
    return float(np.mean(pre[:, None] > epi[None, :]) + .5 * np.mean(pre[:, None] == epi[None, :]))


def readings(r):
    out = hd.readings(r)
    t10, t90 = share_time(r, -1, .1), share_time(r, -1, .9)
    out.update(settle=None if t10 is None or t90 is None else t90 - t10, t10=t10, t90=t90)
    return out


def score(table, reference):
    """`table`: this study's runs by name; `reference`: the frozen controls by history."""
    out, stats = dict.fromkeys(FORECASTS), {}
    new = {name(j): table.get(name(j)) for j in jobs()}
    ok = {k: v is not None and clean(v, k.rsplit('-', 1)[0]) for k, v in new.items()}
    ref_ok = {k: hd.clean(v, None) for k, v in reference.items()}
    stats.update(total=len(new), clean=sum(ok.values()), unclean=sorted(k for k, v in ok.items() if not v),
                 reference_unclean=sorted(str(k) for k, v in ref_ok.items() if not v))
    out['S1'] = all(ok.values())
    read = {k: readings(v) for k, v in new.items() if ok[k]}
    frozen = {k: readings(reference[k]) for k in SEEDS if ref_ok[k]}
    stats['runs'], stats['frozen'] = read, {str(k): v for k, v in frozen.items()}
    most = lambda flags: sum(bool(f) for f in flags) >= T['min_histories']
    mean = lambda rows, key: float(np.mean([v[key] for v in rows]))
    ctrl = {k: read.get(f'spread_control-{k}') for k in SEEDS}
    have = lambda d: all(d.get(k) is not None for k in SEEDS)
    for arm, (kept, band, rise, direction) in (('spread_fgf4_half', ('S2', 'S3', 'S4', None)),
                                               ('spread_gata6_half', ('S6', None, None, 'S7'))):
        het = {k: read.get(f'{arm}-{k}') for k in SEEDS}
        if not (have(het) and have(ctrl)):
            continue
        h, c = [het[k] for k in SEEDS], [ctrl[k] for k in SEEDS]
        ratio = mean(h, 'pre') / mean(c, 'pre') if mean(c, 'pre') > 0. else None
        stats[arm] = dict(pre=[v['pre'] for v in h], pre_control=[v['pre'] for v in c], epi=[v['epi'] for v in h],
                          epi_control=[v['epi'] for v in c], ratio=ratio, counts=[[v['nanog'], v['gata6'], v['undecided']] for v in h],
                          kept=[(u['pre'] / v['pre'] if v['pre'] else None) for u, v in zip(h, c)],
                          early_undecided=[v['stages']['32-63'][2] if v['stages']['32-63'] else None for v in h],
                          t_pre=[v['t_pre'] for v in h], t_pre_control=[v['t_pre'] for v in c])
        out[kept] = most(u['pre'] >= T['kept'] * v['pre'] and u['gata6'] > 0 for u, v in zip(h, c))
        if band:
            out[band] = ratio is not None and T['band'][0] <= ratio <= T['band'][1]
        if rise:
            out[rise] = most(u['epi'] > v['epi'] for u, v in zip(h, c)) and mean(h, 'epi') - mean(c, 'epi') >= T['rise']
        if direction:
            out[direction] = most(u['pre'] < v['pre'] and u['epi'] > v['epi'] for u, v in zip(h, c))
        if arm == 'spread_fgf4_half':
            out['S13'] = most(e is not None and e >= T['early'] for e in stats[arm]['early_undecided'])
    if have(ctrl) and len(frozen) == len(SEEDS):
        c, f = [ctrl[k] for k in SEEDS], [frozen[k] for k in SEEDS]
        out['S5'] = most(abs(u['pre'] - v['pre']) <= T['same'] for u, v in zip(c, f))
        tables = [v['stages']['64-89'] for v in c]
        if all(t is not None for t in tables):
            five = np.mean(tables, axis=0).tolist()
            stats['stage64'] = five
            out['S8'] = all(abs(a - b) <= T['stage'] for a, b in zip(five, T['embryo64']))
        pairs = [(u['settle'], v['settle']) for u, v in zip(c, f)]
        stats['settle'] = pairs
        out['S9'] = sum(u is not None and v is not None and u - v >= T['settle'] for u, v in pairs) >= T['min_histories']
        pooled = [p for k in SEEDS for p in early_spread(new[f'spread_control-{k}'])]
        stats['auc'] = auc(pooled)
        stats['auc_cells'] = [sum(l == -1 for l, _ in pooled), sum(l == 1 for l, _ in pooled)]
        out['S10'] = stats['auc'] is not None and stats['auc'] <= T['auc']
        gaps = [abs(u['at128']['strict'] - v['at128']['strict']) for u, v in zip(c, f)]
        stats['strict_gap'] = gaps
        out['S11'] = sum(g <= T['strict'] for g in gaps) >= T['min_histories']
    if all(ok.values()):
        fresh = [read[name(j)] for j in jobs()]
        out['S12'] = all(T['water'][0] <= v['water'] <= T['water'][1] and v['at128'] is not None and v['at128']['cos'] <= T['side']
                         for v in fresh)
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- registration and runs
def pins():
    """Every file half-dose-v1 pinned and this study's four."""
    files = [Path(p) for p in hd.pins()] + [Path(__file__), PROTOCOL, VERIFIER, TEST]
    return {str(p): base.sha256(p) for p in files}


def earlier_code_unchanged():
    return json.loads((hd.OUT / 'registration.json').read_text())['pins'] == hd.pins() and hd.earlier_code_unchanged()


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    if not earlier_code_unchanged():
        raise ValueError('a file pinned by an earlier study has changed')
    reference = load_reference()
    if not all(hd.clean(v, None) for v in reference.values()):
        raise ValueError('a reference run is not clean')
    OUT.mkdir(parents=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, config=clc.CONFIG, model=clc.MODEL,
        gain=[clc.T_GAIN, clc.GAIN], step=STEP, end=END, seeds=SEEDS, arms=ARMS, spread=dict(sd=SPREAD_SD, time=SPREAD_TIME, floor=FLOOR),
        thresholds=T, jobs=[name(j) for j in jobs()], control={str(k): v for k, v in CONTROL.items()},
        reference_runs=reference_hashes(), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table(folder=None):
    folder = Path(folder) if folder else OUT / 'runs'
    return {name(j): json.loads(p.read_text()) for j in jobs() for p in [folder / f'{name(j)}.json'] if p.exists()}


def cmd_score():
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['reference_runs'] != reference_hashes():
        raise ValueError('a reference run file changed since registration')
    summary = score(load_table(), load_reference())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins() or reg['reference_runs'] != reference_hashes():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def cmd_check(folder, end=10.):
    """History 1316 to `end` in every arm and with the spread off: plumbing only, no fate or shape reading printed."""
    os.nice(19)
    folder = Path(folder)
    assert earlier_code_unchanged(), 'a file pinned by an earlier study has changed'
    for k, r in load_reference().items():
        assert hd.clean(r, None) and r['job']['opt'] == json.loads(json.dumps(dict(clc.options('control'), dt=STEP))), k
    print('frozen controls:', len(CONTROL), 'clean, registered options')
    for arm in ('nospread',) + tuple(ARMS):
        opt = dict(clc.options('control'), dt=STEP) if arm == 'nospread' else options(arm)
        task(dict(arm=arm, seed=CHECK_SEED), end=end, folder=folder, opt=opt)
        r = json.loads((folder / 'runs' / f'{arm}-{CHECK_SEED}.json').read_text())
        assert r['error'] is None and abs(r['reached'] - end) < 1e-9, (arm, r['error'])
        s, d = r['spread'], r['dose']
        assert d['calls'] == r['clock_intervals'] == s['calls'], ('network steps and clock intervals differ', d, s)
        if arm == 'nospread':
            assert s['sd'] == 0. and s['applied'] == 0 and all('sp' not in w for w in r['rows'])
        else:
            assert s['sd'] == SPREAD_SD and s['time'] == SPREAD_TIME and s['applied'] == s['calls'], ('spread not applied every step', s)
            assert all(w.get('sp') is not None and len(w['sp']) == w['n'] and None not in w['sp'] for w in r['rows'])
            last = np.array(r['rows'][-1]['sp'])
            print(f'  {arm}: spread values at t = {end}: SD {last.std():.3f} (expected rising toward {SPREAD_SD}), '
                  f'{len(last)} cells')
        print(arm, 'ran to', r['reached'], 'in', round(r['wall']), 's;', r['rows'][-1]['n'], 'cells; network steps', d['calls'])
    a = {w['t']: w['sp'] for w in json.loads((folder / 'runs' / f'spread_control-{CHECK_SEED}.json').read_text())['rows']}
    b = {w['t']: w['sp'] for w in json.loads((folder / 'runs' / f'spread_fgf4_half-{CHECK_SEED}.json').read_text())['rows']}
    assert a == b, 'the spread differs between arms of one history'
    print('spread identical across arms of the history; check completed (no model outcome printed)')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('command', choices=('check', 'register', 'run', 'score'))
    p.add_argument('--workers', type=int, default=2)
    p.add_argument('--folder', default='/tmp/claude-1000/s/496707558058/scratchpad/erk-check')
    a = p.parse_args()
    if a.command == 'check':
        cmd_check(a.folder)
    elif a.command == 'register':
        cmd_register()
    elif a.command == 'run':
        cmd_run(a.workers)
    else:
        print(json.dumps(cmd_score()['outcomes'], indent=1))
