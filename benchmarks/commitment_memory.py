"""Commitment-memory study: does a slow GATA6-driven memory give the stage dependence of the Saiz calibration litters?

Protocol: docs/commitment_memory_protocol.md.  Same model, stage map, time map, observations, baselines and reading
rule as saiz-coupled-calibration-v1 (imported from its pinned runner), with one addition: each cell carries a memory
M relaxing toward G^4/(1+G^4) with time constant `commit_time`, and the genes read gain*level + 3*M.  Variants:

       m4, m8, m16     commit_time 4, 8, 16 (strength 3, threshold 1)

each with a control (5 histories) and a complete block for the four calibration litters and for two later stages.
The later stages (90-120 and >120 cells) give frozen predictions only: no later outcome is read or scored.

Commands: check, register, run, score.
"""
import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import saiz_coupled_calibration as base

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'commitment-memory-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/commitment_memory_protocol.md'
SEEDS, DT, FAR, MARGIN = base.SEEDS, base.DT, base.FAR, base.MARGIN
LITTERS = base.LITTERS
# later stages, frozen predictions only: (benchmark stage, exposure hours, assumed cell count at start)
LATE = {'late_R4': ('R4', 20., 104.), 'late_R6': ('R6', 15., 140.)}
STAGES = {**LITTERS, **LATE}
VARIANTS = dict(m4=4., m8=8., m16=16.)
STRENGTH, THRESHOLD = 3., 1.
REFERENCE_CONTROL = .475                  # control fraction without memory, saiz-coupled-calibration-v1
FORECASTS = dict(C1=.85, C2=.80, C3=.85, C4=.75, C5=.20, C6=.50, C7=.04, C8=.60, C9=.15, C10=.35, C11=.90, C12=.50)


def window(stage, dt=DT):
    _, hours, cells = STAGES[stage]
    start = base.on_grid(base.stage_time(cells), dt)
    return start, base.on_grid(start + hours / base.HOURS_PER_UNIT, dt)


def jobs():
    return [dict(variant=v, stage=s, seed=k) for v in VARIANTS for s in (None, *STAGES) for k in SEEDS]


def key(job):
    return job['variant'], job['stage'], job['seed']


def name(job):
    return '-'.join(str(x) for x in (job['variant'], job['stage'] or 'control', job['seed']))


def plan(job, dt=DT):
    settings = dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34, cavity_ligand='compartment',
                    cavity_ligand_decay=0., commit_strength=STRENGTH, commit_threshold=THRESHOLD, commit_time=VARIANTS[job['variant']])
    if job['stage'] is None:
        marks = sorted({t for s in STAGES for t in window(s, dt)})
        return settings, marks[-1], marks
    start, end = window(job['stage'], dt)
    return {**settings, 'signal_treatment': ((start, FAR, 0., 0.),)}, end, [start, end]


def simulate(job, dt=DT):
    from embryo import live_cavity as lc
    from embryo import pocket_body as pb
    settings, end, _ = plan(job, dt)
    model = pb.BodyCavity(lc.LiveCavityParams.lens(seed=job['seed'], dt=dt, end=end, **settings))
    try:
        return model.run(), model, None
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:]


def summarize(job, result, model, error, dt=DT):
    _, end, marks = plan(job, dt)
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    cells = [dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'], water=s['water'])
             for s in snapshots if hit(s['t'])]
    out = dict(reached=snapshots[-1]['t'] if snapshots else None, planned_end=end, marks=marks, cells=cells,
               history=[dict(t=s['t'], labels=s['labels']) for s in snapshots],
               memory=[m for m in model.commit_trace if hit(m['t'])],
               windows={s: list(window(s, dt)) for s in STAGES}, body_log=model.body_log)
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], wet=last['wet'], share=last['share'], lead=last['lead'], counts=last['counts']),
               first=events[0] if events else None, opens=sum(e['event'] == 'open' for e in events),
               ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), out['wall'], out.get('error', '')[:200]


# ----------------------------------------------------------------------------- scoring
def score(table, obs=None):
    obs = obs or base.observed()
    out, stats = dict.fromkeys(FORECASTS), dict(observed=obs)
    get = lambda v, stage, s: table.get((v, stage, s))
    mean = lambda x: sum(x) / len(x)
    high = lambda r, t: base.fractions(r, t)[0]
    stats['complete'] = sum(base.complete(r) for r in table.values())
    stats['incomplete'] = sorted('-'.join(str(x) for x in k) for k, r in table.items() if not base.complete(r))
    stats['total'] = len(jobs())
    out['C1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    lines = base.baselines(obs)
    stats['baseline_effect_mae'] = {k: base.mae(v, obs) for k, v in lines.items()}
    done = {v: all(base.complete(get(v, stage, s)) for stage in (None, *STAGES) for s in SEEDS) for v in VARIANTS}
    stats['done'] = done
    pred = {}
    for v in VARIANTS:
        if not done[v]:
            continue
        rows = {}
        for stage in STAGES:
            _, end = get(v, None, SEEDS[0])['windows'][stage]
            c = [high(get(v, None, s), end) for s in SEEDS]
            t = [high(get(v, stage, s), end) for s in SEEDS]
            rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t)
            if stage in LITTERS:
                rows[stage].update(control_error=mean(c) - obs[stage]['control'], treated_error=mean(t) - obs[stage]['treated'],
                                   effect_error=mean(t) - mean(c) - obs[stage]['effect'])
        pred[v] = rows
        stats[f'effect_mae_{v}'] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        stats[f'gate_{v}'] = all(abs(rows[l][k]) <= MARGIN for l in LITTERS for k in ('control_error', 'treated_error', 'effect_error'))
        last = max(get(v, None, SEEDS[0])['marks'])
        stats[f'control_end_{v}'] = mean([high(get(v, None, s), last) for s in SEEDS])
        mem = {}
        for s in SEEDS:
            r = get(v, None, s)
            snap, m = base.at(r['cells'], last), base.at(r['memory'], last)
            for lab, x in zip(snap['labels'], m['memory']):
                mem.setdefault(lab, []).append(x)
        stats[f'memory_end_{v}'] = {str(k): [min(x), max(x)] for k, x in mem.items()}
    stats['predictions'] = pred
    r3 = [l for l in LITTERS if LITTERS[l][0] == 'R3']
    if all(done.values()):
        out['C2'] = all(abs(stats[f'control_end_{v}'] - REFERENCE_CONTROL) <= .05 for v in VARIANTS)
        out['C7'] = any(stats[f'gate_{v}'] for v in VARIANTS)
        errors = []
        for l in LITTERS:                                  # variant chosen without litter l, then used to predict it
            rest = [m for m in LITTERS if m != l]
            best = min(VARIANTS, key=lambda v: sum((pred[v][m]['effect'] - obs[m]['effect'])**2 for m in rest))
            errors.append(abs(pred[best][l]['effect'] - obs[l]['effect']))
            stats.setdefault('chosen_without', {})[l] = best
        stats['effect_mae_chosen'] = mean(errors)
        out['C8'] = stats['effect_mae_chosen'] < stats['baseline_effect_mae']['others_mean']
        out['C9'] = stats['effect_mae_chosen'] < stats['baseline_effect_mae']['duration']
        out['C10'] = any(pred[v][l]['control'] + .05 < pred[v][l]['treated'] < .95 for v in VARIANTS for l in r3)
    if 'm4' in pred:
        p = pred['m4']
        out['C3'] = all(abs(p[l]['effect']) <= .05 for l in r3)
        out['C4'] = stats['effect_mae_m4'] < stats['baseline_effect_mae']['others_mean']
        out['C5'] = stats['effect_mae_m4'] < stats['baseline_effect_mae']['duration']
        out['C11'] = all(abs(p[s]['effect']) <= .05 for s in LATE)
        out['C12'] = p['072814_R3P']['treated'] >= .95
    if 'm16' in pred:
        out['C6'] = all(pred['m16'][l]['treated'] >= .95 for l in r3)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(base.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', PROTOCOL, ROOT / 'tests/test_commitment_memory.py',
             ROOT / 'tests/test_commitment_memory_study.py', ROOT / 'tests/test_signal_treatment.py',
             ROOT / 'benchmarks/stage_response/README.md', ROOT / 'reviews/2026-12-08-claude-commitment-memory-verify.py',
             base.DATA / 'calibration_embryos.json', base.DATA / 'split.json']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        windows={s: window(s) for s in STAGES}, jobs=len(jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    table = {}
    for job in jobs():
        path = OUT / 'runs' / f'{name(job)}.json'
        if path.exists():
            table[key(job)] = json.loads(path.read_text())
    return table


def cmd_score():
    summary = score(load_table())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    order = sorted(jobs(), key=lambda j: -plan(j)[1])
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in order]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def check_one(kind):
    job = dict(variant='m8', stage=kind, seed=1316)
    out = summarize(job, *simulate(job, dt=.5), dt=.5)
    return kind, json.loads(json.dumps(out))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5, one variant, control and every stage, through
    summary and scoring (the one variant's runs stand in for all three).  No model outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = [None, *STAGES]
    with ProcessPoolExecutor(len(kinds)) as pool:
        made = dict(pool.map(check_one, kinds))
    for kind, out in made.items():
        print(kind or 'control', 'finished' if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    table = {key(j): dict(made[j['stage']], job=j) for j in jobs()}
    result = score(table)
    assert all('error' not in v for v in made.values())
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=10)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
