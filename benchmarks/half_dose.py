"""Does the frozen configuration predict the heterozygote phenotypes it was never tuned on? (half-dose-v1)

Protocol: docs/half_dose_protocol.md.  The configuration is the frozen one (coupled-lead-confirmation-v1's control at
the converged step 0.0625); no setting is changed.  Each arm halves one production rate from the zygote on:

    fgf4_half    every cell's signal secretion rate x 0.5                        histories 1501-1505
    gata6_half   the GATA6 production term S / (1 + N^2) x 0.5 (decay unchanged) histories 1501-1505
    reference    the existing half-step control runs, read and never rerun (their hashes are pinned):
                 control_fine 1501, 1502 (confirmation study), half 1503-1505 (step-convergence study);
                 quarter 1501, 1502 serve as the run-to-run and step noise reference (not scored)

The model class below subclasses the screen's class; no pinned file is edited.  GPU energy gradient (declared).
Commands: check, register, run, score.
"""
import argparse, json, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from unittest.mock import patch

import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import coupled_lead_step_convergence as conv
from benchmarks import explore_retention as x

pb = x.pb
base, ROOT, BENCH = clc.base, clc.ROOT, clc.BENCH
STUDY = 'half-dose-v1'
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/half_dose_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-17-claude-half-dose-verify.py'
TEST = ROOT / 'tests/test_half_dose_study.py'
SEEDS, CHECK_SEED, STEP, END = clc.SEEDS, 1316, .0625, clc.END
ARMS = dict(fgf4_half=dict(fgf4_dose=.5), gata6_half=dict(gata6_dose=.5))
CONTROL = {1501: ('confirmation', 'control_fine-1501'), 1502: ('confirmation', 'control_fine-1502'),
           1503: ('convergence', 'half-1503'), 1504: ('convergence', 'half-1504'), 1505: ('convergence', 'half-1505')}
NOISE = {1501: ('convergence', 'quarter-1501'), 1502: ('convergence', 'quarter-1502')}
FOLDER = dict(confirmation=BENCH / clc.STUDY / 'runs', convergence=BENCH / conv.STUDY / 'runs')
REFERENCE_STEP = {'control_fine': .0625, 'half': .0625, 'quarter': .03125}
T = dict(drop=.05, rise=.05, kept=.25, band=(.25, .85), icm=4, early=80., late=5., later=.5, min_cells=3, min_histories=4,
         water=(335., 525.), in128=(23., 46.), side=-.9, strict=4.)
FORECASTS = dict(H1=0.80, F1=0.93, F2=0.22, F3=0.18, F4=0.90, F5=0.60, F6=0.12, G1=0.85, G2=0.45, G3=0.35, G4=0.80, G5=0.30, G6=0.50,
                 C1=0.85, C2=0.70, C3=0.80, C4=0.45)


# ----------------------------------------------------------------------------- the two halved rates
def dose_kinetics(kin, dose):
    """The reaction equations with GATA6 production scaled by `dose`.  The GATA6 row is (P - G) / tau_g with
    P = S / (1 + N^2); (dose P - G) / tau_g = dose (P - G) / tau_g - (1 - dose) G / tau_g, so the unpatched functions
    are reused and nothing about P is restated here.  Returns (rhs, jacobian) taking the state [N, G, S]."""
    raw_rhs, raw_jac, n, tau = kin.rhs, kin.jacobian, kin.n, kin.tau_g
    rows = np.arange(n, 2 * n)

    def rhs(state):
        value = np.array(raw_rhs(state), float)
        value[n:2 * n] = dose * value[n:2 * n] - (1. - dose) * np.asarray(state, float)[n:2 * n] / tau
        return value

    def jacobian(state):
        value = np.array(raw_jac(state), float)
        value[n:2 * n] *= dose
        value[rows, rows] -= (1. - dose) / tau
        return value

    return rhs, jacobian


class DoseCavity(x.ExploreCavity):
    """The screen's model with a signal-secretion dose and a GATA6-production dose (1 = the model unchanged)."""
    made = []                                # models built in this process (the runner reads the last one's counters)

    def __init__(self, params, beta=0., inherit=False, fgf4_dose=1., gata6_dose=1., **opt):
        super().__init__(params, beta=beta, inherit=inherit, **opt)
        self.fgf4_dose, self.gata6_dose = float(fgf4_dose), float(gata6_dose)
        self.hd_calls = self.hd_intervals = 0   # network steps taken; network intervals integrated with the GATA6 dose
        DoseCavity.made.append(self)

    def grn_step(self, vols, rates, g, capacity, amounts, reaction, t, dt, clock):
        self.hd_calls += 1
        if self.fgf4_dose != 1.:
            rates = np.array(rates, float)
            rates[:, 0] = rates[:, 0] * self.fgf4_dose          # column 0: secretion capacity (column 1, uptake, untouched)
        if self.gata6_dose == 1.:
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)
        native, dose = pb.ref.integrate_grn_interval, self.gata6_dose

        def integrate(net, *args, **kwargs):
            rhs, jacobian = dose_kinetics(net.kinetics, dose)
            self.hd_intervals += 1
            with patch.object(net.kinetics, 'rhs', rhs), patch.object(net.kinetics, 'jacobian', jacobian):
                return native(net, *args, **kwargs)

        # the patch sits on the concentration equations, below the screen's reaction clock, so the clock scales the
        # halved production exactly as it scales the native one
        with patch.object(pb.ref, 'integrate_grn_interval', integrate):
            return super().grn_step(vols, rates, g, capacity, amounts, reaction, t, dt, clock)


# ----------------------------------------------------------------------------- runs
def options(arm):
    return dict(clc.options('control'), dt=STEP, **ARMS[arm])


def jobs():
    return [dict(arm=a, seed=k) for k in SEEDS for a in ARMS]


name = lambda j: f"{j['arm']}-{j['seed']}"


def task(job, end=END, folder=None, opt=None):
    """One run through the screen's own `run_one` with the dose class, written to this study's `runs` folder; the
    signal each cell reads and the dose record are added to the saved file."""
    x.ExploreCavity, x.OUT = DoseCavity, (Path(folder) if folder else OUT)        # in this process only
    DoseCavity.made.clear()
    out = x.run_one(dict(batch='runs', arm=job['arm'], seed=job['seed'], end=end, opt=opt or options(job['arm']), max_wall=None))
    model, path = DoseCavity.made[-1], x.OUT / 'runs' / f"{name(job)}.json"
    r = json.loads(path.read_text())
    signal = {round(float(s['t']), 8): np.asarray(s['state'], float) for s in model.snapshots}
    for row in r['rows']:
        state = signal.get(round(float(row['t']), 8))
        if state is not None and state.ndim == 2 and state.shape == (row['n'], 3):
            row['f'] = np.round(state[:, 2], 4).tolist()
    r['dose'] = dict(fgf4=model.fgf4_dose, gata6=model.gata6_dose, calls=model.hd_calls, intervals=model.hd_intervals)
    path.write_text(json.dumps(r))
    return out


def reference_files():
    return {tag: FOLDER[study] / f'{tag}.json' for study, tag in list(CONTROL.values()) + list(NOISE.values())}


def reference_hashes():
    return {tag: base.sha256(p) for tag, p in reference_files().items()}


def load_reference():
    return {tag: json.loads(p.read_text()) for tag, p in reference_files().items()}


# ----------------------------------------------------------------------------- readings and scoring
def clean(r, arm=None):
    """The confirmation study's clean rule, the half step, and (for a dose arm) the registered dose applied at every
    network step."""
    if not clc.clean(r) or abs(r['rows'][1]['t'] - r['rows'][0]['t'] - STEP) > 1e-9:
        return False
    if arm is None:
        return True
    d = r.get('dose') or {}
    want = dict(dict(fgf4_dose=1., gata6_dose=1.), **ARMS[arm])
    return (d.get('fgf4') == want['fgf4_dose'] and d.get('gata6') == want['gata6_dose'] and d.get('calls', 0) > 0
            and d.get('intervals') == (d['calls'] if want['gata6_dose'] != 1. else 0))


def half_time(r, sign):
    """First time from 32 cells at which the share of ICM-class cells carrying `sign` reaches half its final value;
    None when fewer than T['min_cells'] ICM-class cells carry it at the end."""
    last = r['rows'][-1]
    m = clc.icm(last)
    final = int((np.array(last['labels'])[m] == sign).sum())
    if final < T['min_cells'] or not m.sum():
        return None
    goal = .5 * final / m.sum()
    for w in r['rows']:
        if w['n'] >= 32:
            m = clc.icm(w)
            if m.sum() and (np.array(w['labels'])[m] == sign).mean() >= goal:
                return float(w['t'])
    return None


def readings(r):
    c = clc.readings(r)
    icm = c['icm']
    return dict(icm=icm, nanog=c['icm_nanog'], gata6=c['icm_gata6'], undecided=icm - c['icm_nanog'] - c['icm_gata6'],
                pre=c['icm_gata6'] / icm if icm else None, epi=c['icm_nanog'] / icm if icm else None, stages=c['stages'],
                t_pre=half_time(r, -1), t_epi=half_time(r, 1), water=c['water'], at64=c['at64'], at128=c['at128'], end=c['end'],
                nanog_all=c['nanog_all'], clone=c['clone'])


def score(table, reference):
    """`table`: this study's runs by name; `reference`: the control and noise runs by name."""
    out, stats = dict.fromkeys(FORECASTS), {}
    new = {name(j): table.get(name(j)) for j in jobs()}
    ok = {k: clean(v, k.rsplit('-', 1)[0]) for k, v in new.items()}
    ref_ok = {tag: clc.clean(v) and abs(v['rows'][1]['t'] - v['rows'][0]['t'] - REFERENCE_STEP[tag.rsplit('-', 1)[0]]) < 1e-9
              for tag, v in reference.items()}
    stats.update(total=len(new), clean=sum(ok.values()), unclean=sorted(k for k, v in ok.items() if not v),
                 reference_unclean=sorted(k for k, v in ref_ok.items() if not v))
    out['H1'] = all(ok.values())
    read = {k: readings(v) for k, v in new.items() if ok[k]}
    read.update({tag: readings(reference[tag]) for tag in reference if ref_ok[tag]})
    stats['runs'] = read
    control = {k: read.get(CONTROL[k][1]) for k in SEEDS}
    stats['noise'] = {str(k): (None if read.get(NOISE[k][1]) is None or control[k] is None else
                               dict(pre=abs(read[NOISE[k][1]]['pre'] - control[k]['pre']), epi=abs(read[NOISE[k][1]]['epi'] - control[k]['epi'])))
                      for k in NOISE}
    most = lambda flags: sum(bool(f) for f in flags) >= T['min_histories']
    for arm, P in (('fgf4_half', 'F'), ('gata6_half', 'G')):
        het = {k: read.get(f'{arm}-{k}') for k in SEEDS}
        if any(v is None for v in het.values()) or any(v is None for v in control.values()):
            continue
        h, c = [het[k] for k in SEEDS], [control[k] for k in SEEDS]
        mean = lambda rows, key: float(np.mean([v[key] for v in rows]))
        ratio = mean(h, 'pre') / mean(c, 'pre') if mean(c, 'pre') > 0. else None
        s = stats[arm] = dict(pre=[v['pre'] for v in h], pre_control=[v['pre'] for v in c], epi=[v['epi'] for v in h], epi_control=[v['epi'] for v in c],
                              counts=[[v['nanog'], v['gata6'], v['undecided']] for v in h], counts_control=[[v['nanog'], v['gata6'], v['undecided']] for v in c],
                              ratio=ratio, icm=[v['icm'] for v in h], icm_control=[v['icm'] for v in c],
                              early_undecided=[v['stages']['32-63'][2] if v['stages']['32-63'] else None for v in h],
                              t_pre=[v['t_pre'] for v in h], t_pre_control=[v['t_pre'] for v in c], t_epi=[v['t_epi'] for v in h], t_epi_control=[v['t_epi'] for v in c],
                              stages={b: [v['stages'][b] for v in h] for b in h[0]['stages']})
        out[P + '1'] = most(u['pre'] < v['pre'] for u, v in zip(h, c)) and mean(c, 'pre') - mean(h, 'pre') >= T['drop']
        out[P + '2'] = most(u['pre'] >= T['kept'] * v['pre'] and u['gata6'] > 0 for u, v in zip(h, c))
        out[P + '3'] = ratio is not None and T['band'][0] <= ratio <= T['band'][1]
        out[P + '4'] = most(u['epi'] > v['epi'] for u, v in zip(h, c)) and mean(h, 'epi') - mean(c, 'epi') >= T['rise']
        if arm == 'fgf4_half':
            out['F5'] = all(abs(u['icm'] - v['icm']) <= T['icm'] for u, v in zip(h, c))
            out['F6'] = most(e is not None and e >= T['early'] for e in s['early_undecided'])
        else:
            late = lambda rows: [v['stages']['90-119'][2] if v['stages']['90-119'] else None for v in rows]
            if all(e is not None for e in late(h) + late(c)):
                s['late_undecided'], s['late_undecided_control'] = late(h), late(c)
                out['G5'] = float(np.mean(late(h)) - np.mean(late(c))) >= T['late']
            pairs = [(u['t_pre'], v['t_pre']) for u, v in zip(h, c) if u['t_pre'] is not None and v['t_pre'] is not None]
            if len(pairs) >= T['min_histories']:
                out['G6'] = sum(u - v >= T['later'] for u, v in pairs) >= T['min_histories']
    if all(ok.values()):
        fresh = [read[name(j)] for j in jobs()]
        out['C1'] = all(T['water'][0] <= v['water'] <= T['water'][1] for v in fresh)
        out['C2'] = all(v['at128'] is not None and T['in128'][0] <= v['at128']['inside'] <= T['in128'][1] for v in fresh)
        out['C3'] = all(v['at128'] is not None and v['at128']['cos'] <= T['side'] for v in fresh)
        if all(v is not None and v['at128'] is not None for v in control.values()):
            gap = {arm: [abs(read[f'{arm}-{k}']['at128']['strict'] - control[k]['at128']['strict']) for k in SEEDS] for arm in ARMS}
            stats['strict_gap'] = gap
            out['C4'] = all(sum(g <= T['strict'] for g in gap[arm]) >= T['min_histories'] for arm in ARMS)
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None and FORECASTS[k] is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- registration and runs
def pins():
    """Every file the step-convergence study pinned (which includes the confirmation study's) and this study's four."""
    files = [Path(p) for p in conv.pins()] + [Path(__file__), PROTOCOL, VERIFIER, TEST]
    return {str(p): base.sha256(p) for p in files}


def earlier_code_unchanged():
    """The code the two earlier studies registered is the code on disk now."""
    return (json.loads((BENCH / clc.STUDY / 'registration.json').read_text())['pins'] == clc.pins()
            and json.loads((BENCH / conv.STUDY / 'registration.json').read_text())['pins'] == conv.pins())


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    if not earlier_code_unchanged():
        raise ValueError('a file pinned by an earlier study has changed')
    reference = load_reference()
    if not all(clc.clean(v) for v in reference.values()):
        raise ValueError('a reference run is not clean')
    OUT.mkdir(parents=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, config=clc.CONFIG, model=clc.MODEL,
        gain=[clc.T_GAIN, clc.GAIN], step=STEP, end=END, seeds=SEEDS, arms=ARMS, thresholds=T, jobs=[name(j) for j in jobs()],
        control={str(k): v[1] for k, v in CONTROL.items()}, noise={str(k): v[1] for k, v in NOISE.items()},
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
    """History 1316 through the study's own run path to `end` (past 32 cells and the pump's start) in both arms and
    with both doses at 1: only the plumbing is asserted, and no fate or shape reading is printed.  Also: the
    reference files load, are clean, carry the registered options and can be read."""
    os.nice(19)
    folder = Path(folder)
    assert earlier_code_unchanged(), 'a file pinned by an earlier study has changed'
    reference = load_reference()
    for tag, r in reference.items():
        arm = tag.rsplit('-', 1)[0]
        want = dict(clc.options('control'), dt=REFERENCE_STEP[arm])
        assert clc.clean(r) and r['job']['opt'] == json.loads(json.dumps(want)) and r['job']['end'] == END, tag
        assert abs(r['rows'][1]['t'] - r['rows'][0]['t'] - REFERENCE_STEP[arm]) < 1e-9, tag
        readings(r)
    print('reference runs:', len(reference), 'clean, registered options, readable')
    for arm in ('plain',) + tuple(ARMS):
        opt = dict(clc.options('control'), dt=STEP) if arm == 'plain' else options(arm)
        task(dict(arm=arm, seed=CHECK_SEED), end=end, folder=folder, opt=opt)
        r = json.loads((folder / 'runs' / f'{arm}-{CHECK_SEED}.json').read_text())
        assert r['error'] is None and abs(r['reached'] - end) < 1e-9, (arm, r['error'])
        saved, d = r['job']['opt'], r['dose']
        assert {k: saved[k] for k in clc.CONFIG} == clc.CONFIG and saved['settings']['commit_time'] == .5 and saved['dt'] == STEP
        assert [list(v) for v in saved['settings']['signal_treatment']] == [list(v) for v in clc.windows()]
        want = dict(dict(fgf4_dose=1., gata6_dose=1.), **ARMS.get(arm, {}))
        assert d['fgf4'] == want['fgf4_dose'] and d['gata6'] == want['gata6_dose'] and d['calls'] > 0
        assert d['intervals'] == (d['calls'] if want['gata6_dose'] != 1. else 0), ('GATA6 dose not applied at every network step', d)
        assert d['calls'] == r['clock_intervals'], ('network steps and clock intervals differ', d, r['clock_intervals'])
        rows = r['rows']
        assert abs(rows[1]['t'] - rows[0]['t'] - STEP) < 1e-12 and abs(len(rows) * STEP - end) < 1e-9
        assert all('f' in w and len(w['f']) == w['n'] and min(w['f']) >= 0. for w in rows), 'signal reading missing'
        last = rows[-1]
        assert last['n'] > 32 and r['part_divisions'] == last['n'] - 32
        assert r['checks']['max_ligand_error'] <= clc.T['ligand'] and 'out_um2' in last and clc.stage_table(r)['32-63'] is not None
        if all(k in last for k in ('ctr', 'cav', 'cav_face')):
            readings(r)
        print(arm, 'ran to', r['reached'], 'on', r['device'], 'in', round(r['wall']), 's;', last['n'], 'cells; network steps', d['calls'],
              '; dosed intervals', d['intervals'])
    print('check completed (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--folder', required=True); c.add_argument('--end', type=float, default=10.)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.folder, args.end)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
