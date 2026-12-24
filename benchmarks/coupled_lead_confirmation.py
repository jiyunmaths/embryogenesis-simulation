"""Does the exploratory coupled lead hold on histories it was never tuned on or looked at? (coupled-lead-confirmation-v1)

Protocol: docs/coupled_lead_confirmation_protocol.md.  The configuration is the exploratory screen's `k2/layer_combo`
(benchmarks/explore_retention.py, class `ExploreCavity`), frozen here as a literal table and run unchanged:

    mechanics     apolar outside tension k 1.5 from 32 cells, ICM-class polarity lock, soft seal 100, 4 guarded descent
                  steps per time step, polarity beta 0.8, cohesion 0.5, NANOG-high cavity-face tension x3 (layering)
    identity      reaction clock 3 (z 0.4); unequal inheritance 5% from 32 cells; commitment time 0.5
    signalling    every cell reads gain 1.15 x the ligand level from t = 16

Arms (all to t = 27, 128 cells):

    control                     histories 1501-1505
    block_032514_R4             signal block from t = 19.0  (the litter's start stage)          1501-1505
    block_051514_R3             signal block from t = 18.25                                     1501-1505
    block_041114_R5             signal block from t = 10.0                                      1501, 1502
    block_072814_R3P            signal block from t = 12.125                                    1501, 1502
    control_repeat              the control run a second time (run-to-run noise)                1501, 1502
    control_fine                the control at half the time step (0.0625)                      1501, 1502

GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import one_clock as oc
from benchmarks import control_split as cs
from benchmarks import trophectoderm_layer as tl
from benchmarks import early_clock_division as ecd
from benchmarks import engulfment_threshold as et
from benchmarks import explore_retention as x
from benchmarks import mouse_blastocyst_mechanics as mbm
from benchmarks import saiz_coupled_calibration as sc
from embryo import reference_model as rm

base, ROOT, BENCH = oc.base, oc.ROOT, oc.BENCH
STUDY = 'coupled-lead-confirmation-v1'
OUT = BENCH / STUDY
PROTOCOL = ROOT / 'docs/coupled_lead_confirmation_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-15-claude-coupled-lead-confirmation-verify.py'
TEST = ROOT / 'tests/test_coupled_lead_confirmation_study.py'
SEEDS, SUBSET, CHECK_SEED = (1501, 1502, 1503, 1504, 1505), (1501, 1502), 1316
DT, FINE, END, T32 = x.DT, .0625, 27., x.T32
T_GAIN, GAIN = 16., 1.15
CONFIG = dict(k=1.5, k_from=T32, lock=True, enclosed=False, seal=100., relax_n=4, beta=.8, coh=.5, clock=3., clock_z=.4,
              cav_n=3., part=.05, part_from=32)
MODEL = dict(commit_time=.5)
LATE, EARLY = {'032514_R4': 19., '051514_R3': 18.25}, {'041114_R5': 10., '072814_R3P': 12.125}
LITTERS = {**LATE, **EARLY}
# open Saiz table, share of ICM cells: EPI / PrE / double-positive + double-negative (percent)
STAGES = {(32, 63): (15.0, 1.4, 83.6), (64, 89): (17.0, 35.0, 47.9), (90, 119): (37.9, 50.3, 11.8), (120, 999): (48.1, 47.3, 4.6)}
T = dict(undecided=.80, stage=10., balance=(.35, .65), clone=.02, late=.07, treated=.98, mae=10., hours=13.8, in64=18., in128=(23., 46.),
         strict128=20., side=-.9, water=(335., 525.), deep=4, deep_nanog=.8, lining_gata6=.7, loss=-4., repeat=.03, fine=.05,
         fine_inside=8., ligand=1e-9, ledger=1e-2, cut=10., shuffles=2000, shuffle_seed=20261215)
FORECASTS = dict(K1=0.65, K2=0.93, K3=0.15, K4=0.80, K5=0.85, K6=0.60, K7=0.55, K8=0.60, K9=0.95, K10=0.92, K11=0.60, K12=0.95, K13=0.04, K14=0.92, K15=0.65, K16=0.93, K17=0.95, K18=0.88, K19=0.82, K20=0.62, K21=0.88, K22=0.78, K23=0.40, K24=0.80)


def windows(block=None):
    """Signal windows (start, stop, gain, offset): gain from T_GAIN; a block is gain 0 from its start to the end."""
    return ((T_GAIN, 1e9, GAIN, 0.),) if block is None else ((T_GAIN, block, GAIN, 0.), (block, 1e9, 0., 0.))


def options(arm):
    block = LITTERS[arm[len('block_'):]] if arm.startswith('block_') else None
    opt = dict(CONFIG, settings=dict(MODEL, signal_treatment=windows(block)))
    return dict(opt, dt=FINE) if arm == 'control_fine' else opt


def jobs():
    out = [dict(arm='control', seed=k) for k in SEEDS]
    out += [dict(arm='block_' + l, seed=k) for l in LATE for k in SEEDS]
    out += [dict(arm='block_' + l, seed=k) for l in EARLY for k in SUBSET]
    out += [dict(arm=a, seed=k) for a in ('control_repeat', 'control_fine') for k in SUBSET]
    return out


name = lambda j: f"{j['arm']}-{j['seed']}"


def task(job, end=END, folder=None):
    """One run through the screen's own `run_one`, written to this study's `runs` folder."""
    x.OUT = Path(folder) if folder else OUT
    return x.run_one(dict(batch='runs', arm=job['arm'], seed=job['seed'], end=end, opt=options(job['arm']), max_wall=None))


# ----------------------------------------------------------------------------- measurements
def clean(r):
    if r is None or r['error'] or r['reached'] is None or r['reached'] < END - 1e-9 or not r['rows'] or r['rows'][-1]['n'] != 128:
        return False
    c = r['checks']
    return (c['max_ligand_error'] is not None and c['max_ligand_error'] <= T['ligand'] and c['lens_ledger_pl'] is not None
            and abs(c['lens_ledger_pl']['residual']) <= T['ledger'] and r['part_divisions'] == 96
            and all(k in r['rows'][-1] for k in ('ctr', 'cav', 'cav_face', 'out_um2')))


def icm(w):
    return np.array([c == 'I' for c in w['cls']])


def stage_table(r):
    """Per stage bin: frame means of the NANOG / GATA6 / undecided share of ICM-class cells (percent)."""
    out = {}
    for lo, hi in STAGES:
        rows = [np.array(w['labels'])[icm(w)] for w in r['rows'] if lo <= w['n'] <= hi]
        rows = [v for v in rows if len(v)]
        out[f'{lo}-{hi}'] = [float(100. * np.mean([(v == s).mean() for v in rows])) for s in (1, -1, 0)] if rows else None
    return out


def clonality(w):
    """Among decided ICM-class cells: the share carrying the majority label of their 32-cell ancestor, and the 95th
    percentile of the same share when the labels are shuffled among those cells."""
    sel = [(a, l) for a, l, c in zip(w['addresses'], w['labels'], w['cls']) if c == 'I' and l != 0]
    if len(sel) < 4:
        return None
    lab = np.array([l for _, l in sel])
    groups = {}
    for i, (a, _) in enumerate(sel):
        groups.setdefault(a[:5], []).append(i)
    agree = lambda v: sum(max(Counter(v[g].tolist()).values()) for g in groups.values()) / len(v)
    rng = np.random.default_rng(T['shuffle_seed'])
    return dict(n=len(sel), agree=float(agree(lab)), shuffled95=float(np.percentile([agree(rng.permutation(lab)) for _ in range(T['shuffles'])], 95)))


def geometry(w):
    """One saved step: counts of inside cells, the inner mass's side of the cavity, and the two layers with their labels."""
    out, ctr, cav, face = (np.array(w[k], float) for k in ('out_um2', 'ctr', 'cav', 'cav_face'))
    lab = np.array(w['labels'])
    inside = out < T['cut']
    axis = cav / max(np.linalg.norm(cav), 1e-9)
    mass = ctr[inside].mean(0) if inside.any() else np.zeros(3)
    lining, deep = inside & (face > T['cut']), inside & (face <= T['cut'])
    count = lambda m: dict(n=int(m.sum()), nanog=int(np.sum(m & (lab == 1))), gata6=int(np.sum(m & (lab == -1))))
    return dict(strict=w['inner'].count('1'), inside=int(inside.sum()), cos=float(mass @ axis / max(np.linalg.norm(mass), 1e-9)),
                deep=count(deep), lining=count(lining))


def shape_at(r, n):
    rows = [geometry(w) for w in r['rows'] if w['n'] == n and 'ctr' in w and 'cav' in w and 'out_um2' in w]
    if not rows:
        return None
    return {k: float(np.mean([g[k] for g in rows])) for k in ('strict', 'inside', 'cos')}


def readings(r):
    w = r['rows'][-1]
    lab, m = np.array(w['labels']), icm(w)
    return dict(stages=stage_table(r), nanog_all=float((lab == 1).mean()), icm=int(m.sum()), icm_nanog=int((lab[m] == 1).sum()),
                icm_gata6=int((lab[m] == -1).sum()), clone=clonality(w), at64=shape_at(r, 64), at128=shape_at(r, 128),
                end=geometry(w), water=float(w['water_pl']), rejected=r['rejected_steps'], crossing=r['max_crossing'],
                surface=r['surface_area_max'], wall=r['wall'])


def score(table, observed=None):
    observed = observed if observed is not None else sc.observed()
    out, stats = dict.fromkeys(FORECASTS), {}
    R = {name(j): table.get(name(j)) for j in jobs()}
    ok = {k: clean(v) for k, v in R.items()}
    stats.update(total=len(R), clean=sum(ok.values()), unclean=sorted(k for k, v in ok.items() if not v))
    out['K1'] = all(ok.values())
    read = {k: readings(v) for k, v in R.items() if ok[k]}
    stats['runs'] = read
    have = lambda arm, seeds: all(f'{arm}-{k}' in read for k in seeds)
    G = lambda arm, seeds: [read[f'{arm}-{k}'] for k in seeds]
    four = lambda flags: sum(bool(f) for f in flags) >= 4
    if have('control', SEEDS):
        c = G('control', SEEDS)
        mean = {b: (np.mean([s['stages'][b] for s in c], 0).tolist() if all(s['stages'][b] for s in c) else None) for b in c[0]['stages']}
        stats['stage_mean'] = mean
        near = lambda b, target: mean[b] is not None and all(abs(u - v) <= T['stage'] for u, v in zip(mean[b], target))
        out['K2'] = four(s['stages']['32-63'] is not None and s['stages']['32-63'][2] >= 100. * T['undecided'] for s in c)
        out['K3'], out['K4'], out['K5'] = near('64-89', STAGES[64, 89]), near('90-119', STAGES[90, 119]), near('120-999', STAGES[120, 999])
        share = [s['icm_nanog'] / s['icm'] if s['icm'] else None for s in c]
        stats['icm_nanog_share'] = share
        out['K6'] = four(v is not None and T['balance'][0] <= v <= T['balance'][1] for v in share)
        out['K7'] = four(s['clone'] is not None and s['clone']['agree'] <= s['clone']['shuffled95'] + T['clone'] for s in c)
        out['K13'] = four(s['at64'] is not None and s['at64']['strict'] >= T['in64'] for s in c)
        out['K14'] = four(s['at128'] is not None and T['in128'][0] <= s['at128']['inside'] <= T['in128'][1] for s in c)
        out['K15'] = four(s['at128'] is not None and s['at128']['strict'] >= T['strict128'] for s in c)
        out['K16'] = four(s['at128'] is not None and s['at128']['cos'] <= T['side'] for s in c)
        out['K17'] = all(T['water'][0] <= s['water'] <= T['water'][1] for s in c)
        part = lambda d: d['nanog'] + d['gata6']
        out['K18'] = four(s['end']['deep']['n'] >= T['deep'] and part(s['end']['deep']) > 0
                          and s['end']['deep']['nanog'] >= T['deep_nanog'] * part(s['end']['deep']) for s in c)
        out['K19'] = four(part(s['end']['lining']) > 0 and s['end']['lining']['gata6'] >= T['lining_gata6'] * part(s['end']['lining']) for s in c)
    effect = {}
    for l, seeds in [(l, SEEDS) for l in LATE] + [(l, SUBSET) for l in EARLY]:
        if have('control', seeds) and have('block_' + l, seeds):
            control, treated = [s['nanog_all'] for s in G('control', seeds)], [s['nanog_all'] for s in G('block_' + l, seeds)]
            effect[l] = dict(control=float(np.mean(control)), treated=float(np.mean(treated)), effect=float(np.mean(treated) - np.mean(control)),
                             observed=observed[l]['effect'], per_history=[t - c for c, t in zip(control, treated)], treated_runs=treated)
    stats['effects'] = effect
    if all(l in effect for l in LATE):
        out['K8'] = all(abs(effect[l]['effect'] - observed[l]['effect']) <= T['late'] for l in LATE)
        out['K9'] = effect['051514_R3']['effect'] > effect['032514_R4']['effect']
    if all(l in effect for l in EARLY):
        out['K10'] = all(v >= T['treated'] for l in EARLY for v in effect[l]['treated_runs'])
    if len(effect) == len(LITTERS):
        mae = 100. * float(np.mean([abs(e['effect'] - e['observed']) for e in effect.values()]))
        stats['effect_mae'] = mae
        out['K11'], out['K12'] = mae <= T['mae'], mae <= T['hours']
    if have('control', SEEDS) and have('block_051514_R3', SEEDS):
        c, b = G('control', SEEDS), G('block_051514_R3', SEEDS)
        if all(s['at128'] is not None for s in c + b):
            change = [v['at128']['strict'] - u['at128']['strict'] for u, v in zip(c, b)]
            stats['block_inside_change'] = change
            out['K20'] = float(np.mean(change)) <= T['loss']
        out['K21'] = four(v['end']['lining']['nanog'] > u['end']['lining']['nanog'] for u, v in zip(c, b))
    if have('control', SUBSET) and have('control_repeat', SUBSET):
        gap = [abs(u['nanog_all'] - v['nanog_all']) for u, v in zip(G('control', SUBSET), G('control_repeat', SUBSET))]
        stats['repeat_gap'] = gap
        out['K22'] = all(g <= T['repeat'] for g in gap)
    if have('control', SUBSET) and have('control_fine', SUBSET):
        c, f = G('control', SUBSET), G('control_fine', SUBSET)
        stats['fine_gap'] = [abs(u['nanog_all'] - v['nanog_all']) for u, v in zip(c, f)]
        out['K23'] = all(g <= T['fine'] for g in stats['fine_gap'])
        if all(s['at128'] is not None for s in c + f):
            stats['fine_inside_gap'] = [abs(u['at128']['strict'] - v['at128']['strict']) for u, v in zip(c, f)]
            out['K24'] = all(g <= T['fine_inside'] for g in stats['fine_inside_gap'])
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None and FORECASTS[k] is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- registration and runs
def pins():
    files = [Path(__file__), Path(x.__file__), Path(et.__file__), Path(ecd.__file__), Path(tl.__file__), Path(oc.__file__), Path(cs.__file__),
             Path(mbm.__file__), Path(sc.__file__), Path(rm.__file__), ROOT / 'benchmarks/inner_retention_volume.py',
             ROOT / 'benchmarks/oriented_division.py', ROOT / 'benchmarks/polar_inheritance.py', ROOT / 'benchmarks/inner_cells.py',
             ROOT / 'benchmarks/pump_capacity.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py', ROOT / 'benchmarks/blastocyst_power_network.py',
             ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/power_cell_batch.py', ROOT / 'embryo/power_partition.py', ROOT / 'embryo/extracellular_amount.py',
             ROOT / 'embryo/extracellular.py', ROOT / 'embryo/regulation.py', PROTOCOL, VERIFIER, TEST]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    if any(v is None for v in FORECASTS.values()):
        raise ValueError('forecasts are not set')
    observed = sc.observed()
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py',
              'embryo/reference_model.py', 'benchmarks/explore_retention.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, config=CONFIG, model=MODEL, gain=[T_GAIN, GAIN],
        litters=LITTERS, stages={f'{a}-{b}': v for (a, b), v in STAGES.items()}, thresholds=T, seeds=SEEDS, subset=SUBSET,
        observed={l: observed[l]['effect'] for l in LITTERS}, clock=dict(et.SETTINGS, extra_division_rounds=1), reference=rm.SETTINGS,
        jobs=[name(j) for j in jobs()], pins=pins()), indent=1))
    print('registered', STUDY)


def load_table(folder=None):
    folder = Path(folder) if folder else OUT / 'runs'
    return {name(j): json.loads(p.read_text()) for j in jobs() for p in [folder / f'{name(j)}.json'] if p.exists()}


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
    order = sorted(jobs(), key=lambda j: j['arm'] != 'control_fine')                 # the two long runs first
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def cmd_check(folder, end=11.):
    """History 1316 through the study's own run path to `end` (past 32 cells and the pump's start), at both time
    steps and with an early block: only the plumbing is asserted, and no fate or shape reading is printed."""
    os.nice(19)
    folder = Path(folder)
    for arm in ('control', 'control_fine', 'block_041114_R5'):
        task(dict(arm=arm, seed=CHECK_SEED), end=end, folder=folder)
        r = json.loads((folder / 'runs' / f'{arm}-{CHECK_SEED}.json').read_text())
        assert r['error'] is None and abs(r['reached'] - end) < 1e-9, (arm, r['error'])
        opt = r['job']['opt']
        assert {k: opt[k] for k in CONFIG} == CONFIG and opt['settings']['commit_time'] == .5 and opt.get('dt') == (FINE if arm == 'control_fine' else None)
        assert [list(v) for v in opt['settings']['signal_treatment']] == [list(v) for v in windows(10. if arm.startswith('block') else None)]
        step = FINE if arm == 'control_fine' else DT
        assert abs(r['rows'][1]['t'] - r['rows'][0]['t'] - step) < 1e-9 and r['rows'][-1]['n'] == 40
        assert r['clock_intervals'] > 0 and r['part_divisions'] == 8 and r['checks']['max_ligand_error'] <= T['ligand']
        last = r['rows'][-1]
        assert 'out_um2' in last and stage_table(r)['32-63'] is not None and {len(a) for a in last['addresses']} == {5, 6}
        body = all(k in last for k in ('ctr', 'cav', 'cav_face'))
        if body:
            readings(r)
        print(arm, 'ran to', r['reached'], 'on', r['device'], 'in', round(r['wall']), 's; geometry reading', 'exercised' if body else 'not available yet')
    print('check completed (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('register', 'score'):
        sub.add_parser(cmd)
    c = sub.add_parser('check'); c.add_argument('--folder', required=True); c.add_argument('--end', type=float, default=11.)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    elif args.cmd == 'check':
        cmd_check(args.folder, args.end)
    else:
        dict(register=cmd_register, score=cmd_score)[args.cmd]()
