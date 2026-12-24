"""Is the confirmed coupled configuration converged in the time step? (coupled-lead-step-convergence-v1)

Protocol: docs/coupled_lead_step_convergence_protocol.md.  The configuration, the run path and every reading are the
confirmation study's (benchmarks/coupled_lead_confirmation.py, imported unchanged); only the time step differs.

    new runs      half      control at step 0.0625     histories 1503, 1504, 1505
                  quarter   control at step 0.03125    histories 1501, 1502
    reference     the confirmation study's own run files, read and never rerun (their hashes are pinned):
                  control (step 0.125) 1501-1505, control_fine (step 0.0625) 1501, 1502, control_repeat 1501, 1502

So every one of the five histories has a coarse and a half-step run, and two have a quarter-step run as well.
GPU energy gradient (declared).  Commands: check, register, run, score.
"""
import argparse, json, os, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import coupled_lead_confirmation as clc
from benchmarks import explore_retention as x

base, ROOT, BENCH = clc.base, clc.ROOT, clc.BENCH
STUDY = 'coupled-lead-step-convergence-v1'
OUT = BENCH / STUDY
REFERENCE = BENCH / clc.STUDY
PROTOCOL = ROOT / 'docs/coupled_lead_step_convergence_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-16-claude-coupled-lead-step-convergence-verify.py'
TEST = ROOT / 'tests/test_coupled_lead_step_convergence_study.py'
SEEDS, HALF_NEW, QUARTER, CHECK_SEED = clc.SEEDS, (1503, 1504, 1505), (1501, 1502), 1316
STEPS = dict(half=.0625, quarter=.03125)
END = clc.END
REFERENCE_RUNS = tuple([f'control-{k}' for k in SEEDS] + [f'{a}-{k}' for a in ('control_fine', 'control_repeat') for k in QUARTER])
BINS = ('64-89', '90-119')
T = dict(strict_gap=8., tight_gap=4., inside_gap=8., share_gap=.05, strict128=20., in128=(23., 46.), in64_gap=3., stage=10., stage_gap=10.,
         water=(335., 525.), side=-.9, deep=4, deep_nanog=.8, lining_gata6=.7, balance=(.35, .65))
FORECASTS = dict(S1=0.70, S2=0.72, S3=0.45, S4=0.72, S5=0.85, S6=0.55, S7=0.85, S8=0.88, S9=0.85, S10=0.60, S11=0.40, S12=0.75, S13=0.85,
                 S14=0.93, S15=0.92, S16=0.82, S17=0.60)


def options(arm):
    return dict(clc.options('control'), dt=STEPS[arm])


def jobs():
    return [dict(arm='quarter', seed=k) for k in QUARTER] + [dict(arm='half', seed=k) for k in HALF_NEW]


name = lambda j: f"{j['arm']}-{j['seed']}"


def task(job, end=END, folder=None):
    """One run through the screen's own `run_one`, written to this study's `runs` folder."""
    x.OUT = Path(folder) if folder else OUT
    return x.run_one(dict(batch='runs', arm=job['arm'], seed=job['seed'], end=end, opt=options(job['arm']), max_wall=None))


def reference_hashes():
    return {tag: base.sha256(REFERENCE / 'runs' / f'{tag}.json') for tag in REFERENCE_RUNS}


def load_reference():
    return {tag: json.loads((REFERENCE / 'runs' / f'{tag}.json').read_text()) for tag in REFERENCE_RUNS}


# ----------------------------------------------------------------------------- scoring
def score(table, reference):
    """`table`: this study's runs by name; `reference`: the confirmation study's runs by name."""
    out, stats = dict.fromkeys(FORECASTS), {}
    new = {name(j): table.get(name(j)) for j in jobs()}
    ok = {k: clc.clean(v) for k, v in new.items()}
    ref_ok = {k: clc.clean(reference.get(k)) for k in REFERENCE_RUNS}
    stats.update(total=len(new), clean=sum(ok.values()), unclean=sorted(k for k, v in ok.items() if not v),
                 reference_unclean=sorted(k for k, v in ref_ok.items() if not v))
    out['S1'] = all(ok.values())
    read = {k: clc.readings(v) for k, v in new.items() if ok[k]}
    read.update({k: clc.readings(reference[k]) for k in REFERENCE_RUNS if ref_ok[k]})
    stats['runs'] = read
    coarse = {k: read.get(f'control-{k}') for k in SEEDS}
    half = {k: read.get(f'control_fine-{k}' if k in QUARTER else f'half-{k}') for k in SEEDS}
    quarter = {k: read.get(f'quarter-{k}') for k in QUARTER}
    repeat = {k: read.get(f'control_repeat-{k}') for k in QUARTER}
    full = lambda *groups: all(v is not None and v['at128'] is not None and v['at64'] is not None for g in groups for v in g)
    gap = lambda a, b, where, key: abs(a[where][key] - b[where][key])
    by = lambda d, keys: [d[k] for k in keys]
    stats['by_step'] = {str(k): {step: (None if r is None else dict(strict128=r['at128'] and r['at128']['strict'], inside128=r['at128'] and r['at128']['inside'],
                                                                 strict64=r['at64'] and r['at64']['strict'], cos128=r['at128'] and r['at128']['cos'],
                                                                 nanog_all=r['nanog_all'], icm=[r['icm'], r['icm_nanog'], r['icm_gata6']], water=r['water'],
                                                                 deep=r['end']['deep'], lining=r['end']['lining'], stages=r['stages'], clone=r['clone']))
                                 for step, r in (('coarse', coarse[k]), ('repeat', repeat.get(k)), ('half', half[k]), ('quarter', quarter.get(k)))}
                        for k in SEEDS}
    if full(by(half, QUARTER), by(quarter, QUARTER)):
        h, q = by(half, QUARTER), by(quarter, QUARTER)
        stats['quarter_strict_gap'] = [gap(u, v, 'at128', 'strict') for u, v in zip(h, q)]
        stats['quarter_inside_gap'] = [gap(u, v, 'at128', 'inside') for u, v in zip(h, q)]
        stats['quarter_share_gap'] = [abs(u['nanog_all'] - v['nanog_all']) for u, v in zip(h, q)]
        out['S2'] = all(g <= T['strict_gap'] for g in stats['quarter_strict_gap'])
        out['S3'] = all(g <= T['tight_gap'] for g in stats['quarter_strict_gap'])
        out['S4'] = all(g <= T['inside_gap'] for g in stats['quarter_inside_gap'])
        out['S5'] = all(g <= T['share_gap'] for g in stats['quarter_share_gap'])
        if all(u['stages'][b] and v['stages'][b] for u, v in zip(h, q) for b in BINS):
            stats['quarter_stage_gap'] = [max(abs(a - c) for b in BINS for a, c in zip(u['stages'][b], v['stages'][b])) for u, v in zip(h, q)]
            out['S17'] = all(g <= T['stage_gap'] for g in stats['quarter_stage_gap'])
    if full(by(coarse, HALF_NEW), by(half, HALF_NEW)):
        c, h = by(coarse, HALF_NEW), by(half, HALF_NEW)
        stats['half_strict_gap'] = [gap(u, v, 'at128', 'strict') for u, v in zip(c, h)]
        stats['half_share_gap'] = [abs(u['nanog_all'] - v['nanog_all']) for u, v in zip(c, h)]
        stats['half_strict64_gap'] = [gap(u, v, 'at64', 'strict') for u, v in zip(c, h)]
        out['S6'] = all(g <= T['strict_gap'] for g in stats['half_strict_gap'])
        out['S7'] = all(v['at128']['strict'] >= T['strict128'] for v in h)
        out['S8'] = all(T['in128'][0] <= v['at128']['inside'] <= T['in128'][1] for v in h)
        out['S9'] = all(g <= T['share_gap'] for g in stats['half_share_gap'])
        out['S10'] = all(g <= T['in64_gap'] for g in stats['half_strict64_gap'])
        part = lambda d: d['nanog'] + d['gata6']
        out['S13'] = all(v['end']['deep']['n'] >= T['deep'] and part(v['end']['deep']) > 0
                         and v['end']['deep']['nanog'] >= T['deep_nanog'] * part(v['end']['deep'])
                         and part(v['end']['lining']) > 0 and v['end']['lining']['gata6'] >= T['lining_gata6'] * part(v['end']['lining']) for v in h)
    if all(v is not None for v in half.values()):
        h = by(half, SEEDS)
        mean = {b: (np.mean([v['stages'][b] for v in h], 0).tolist() if all(v['stages'][b] for v in h) else None) for b in BINS}
        stats['half_stage_mean'] = mean
        near = lambda b, target: mean[b] is not None and all(abs(u - v) <= T['stage'] for u, v in zip(mean[b], target))
        out['S11'], out['S12'] = near('64-89', clc.STAGES[64, 89]), near('90-119', clc.STAGES[90, 119])
    if all(ok.values()):
        fresh = [read[name(j)] for j in jobs()]
        out['S14'] = all(T['water'][0] <= v['water'] <= T['water'][1] for v in fresh)
        out['S15'] = all(v['at128'] is not None and v['at128']['cos'] <= T['side'] for v in fresh)
        out['S16'] = all(v['icm'] > 0 and T['balance'][0] <= v['icm_nanog'] / v['icm'] <= T['balance'][1] for v in fresh)
    return finish(out, stats)


def finish(out, stats):
    out = {k: (bool(v) if v is not None else None) for k, v in out.items()}
    scored = {k: v for k, v in out.items() if v is not None and FORECASTS[k] is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- registration and runs
def pins():
    """Every file the confirmation study pinned, this study's own four files, and the confirmation runner."""
    files = [Path(p) for p in clc.pins()] + [Path(__file__), PROTOCOL, VERIFIER, TEST]
    return {str(p): base.sha256(p) for p in files}


def confirmation_code_unchanged():
    """The code the confirmation study registered is the code on disk now."""
    return json.loads((REFERENCE / 'registration.json').read_text())['pins'] == clc.pins()


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    if any(v is None for v in FORECASTS.values()):
        raise ValueError('forecasts are not set')
    if not confirmation_code_unchanged():
        raise ValueError('a file pinned by the confirmation study has changed')
    reference = load_reference()
    if not all(clc.clean(reference[k]) for k in REFERENCE_RUNS):
        raise ValueError('a reference run is not clean')
    OUT.mkdir(parents=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, config=clc.CONFIG, model=clc.MODEL,
        gain=[clc.T_GAIN, clc.GAIN], steps=STEPS, coarse_step=clc.DT, end=END, seeds=SEEDS, half_new=HALF_NEW, quarter=QUARTER,
        thresholds=T, stages={f'{a}-{b}': v for (a, b), v in clc.STAGES.items()}, jobs=[name(j) for j in jobs()],
        reference_study=clc.STUDY, reference_runs=reference_hashes(), pins=pins()), indent=1))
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
    with ProcessPoolExecutor(workers) as pool:                       # jobs() lists the two long runs first
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def cmd_check(folder, end=10.):
    """History 1316 through the study's own run path to `end` (past 32 cells and the pump's start) at both new time
    steps: only the plumbing is asserted, and no fate or shape reading is printed.  Also: the reference files load,
    are clean and can be read."""
    os.nice(19)
    folder = Path(folder)
    assert confirmation_code_unchanged(), 'a file pinned by the confirmation study has changed'
    reference = load_reference()
    assert all(clc.clean(reference[k]) for k in REFERENCE_RUNS)
    for tag, r in reference.items():
        arm = tag.rsplit('-', 1)[0]
        assert r['job']['opt'] == json.loads(json.dumps(clc.options(arm))) and r['job']['end'] == END, tag
        clc.readings(r)
    print('reference runs:', len(reference), 'clean, registered options, readable')
    for arm in ('quarter', 'half'):
        task(dict(arm=arm, seed=CHECK_SEED), end=end, folder=folder)
        r = json.loads((folder / 'runs' / f'{arm}-{CHECK_SEED}.json').read_text())
        assert r['error'] is None and abs(r['reached'] - end) < 1e-9, (arm, r['error'])
        opt = r['job']['opt']
        assert {k: opt[k] for k in clc.CONFIG} == clc.CONFIG and opt['settings']['commit_time'] == .5 and opt['dt'] == STEPS[arm]
        assert [list(v) for v in opt['settings']['signal_treatment']] == [list(v) for v in clc.windows()]
        rows = r['rows']
        assert abs(rows[1]['t'] - rows[0]['t'] - STEPS[arm]) < 1e-12 and abs(len(rows) * STEPS[arm] - end) < 1e-9
        first32 = min(w['t'] for w in rows if w['n'] >= 32)
        assert abs(first32 - (x.T32 - clc.DT + STEPS[arm])) < 1e-9, ('32 cells first seen at', first32)   # divided at 9.0 at every step, seen one step later
        last = rows[-1]
        assert last['n'] > 32 and r['part_divisions'] == last['n'] - 32 and r['clock_intervals'] > 0
        assert r['checks']['max_ligand_error'] <= clc.T['ligand'] and 'out_um2' in last and clc.stage_table(r)['32-63'] is not None
        body = all(k in last for k in ('ctr', 'cav', 'cav_face'))
        if body:
            clc.readings(r)
        print(arm, 'ran to', r['reached'], 'at step', STEPS[arm], 'on', r['device'], 'in', round(r['wall']), 's;', last['n'], 'cells; descent steps', r['x']['steps'],
              '; geometry reading', 'exercised' if body else 'not available yet')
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
