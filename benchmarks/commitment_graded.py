"""Graded-commitment study: does cell-to-cell spread in commitment time turn the all-or-none response into the graded
one of the Saiz calibration litters, and what does a lock on NANOG-high cells add?

Protocol: docs/commitment_graded_protocol.md.  Stage map, time map, windows, reading rule, observations and baselines
are those of saiz-coupled-calibration-v1 and commitment-memory-v2 (imported from their pinned runners).  Variants
(memory time, lognormal spread of it between cells, NANOG-lock threshold):

    s07   8, 0.7, off        s15   4, 1.5, off        w15   8, 1.5, off        s15n  4, 1.5, 7

each with a control (5 histories) and a complete block for the four calibration litters and for two later stages
(frozen predictions only: no later outcome is read or scored).

Commands: check, register, run, score.
"""
import argparse
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import commitment_memory as v1

base = v1.base
ROOT = v1.ROOT
STUDY = 'commitment-graded-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/commitment_graded_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-08-claude-commitment-graded-verify.py'
SEEDS, DT, FAR, MARGIN = base.SEEDS, base.DT, base.FAR, base.MARGIN
LITTERS, LATE, STAGES, window = v1.LITTERS, v1.LATE, v1.STAGES, v1.window
VARIANTS = dict(s07=(8., .7, 0.), s15=(4., 1.5, 0.), w15=(8., 1.5, 0.), s15n=(4., 1.5, 7.))
STRENGTH, THRESHOLD = v1.STRENGTH, v1.THRESHOLD
REFERENCE_CONTROL = v1.REFERENCE_CONTROL
BEST_WITHOUT_SPREAD = .1443146294506835          # effect error of time 8 without spread, commitment-memory-v2
EARLY, MID = '041114_R5', '072814_R3P'           # litters treated from 37.5 and 46 cells
FORECASTS = dict(G1=.85, G2=.85, G3=.65, G4=.75, G5=.02, G6=.65, G7=.55, G8=.60, G9=.70, G10=.50, G11=.50, G12=.75)


def jobs():
    return [dict(variant=v, stage=s, seed=k) for v in VARIANTS for s in (None, *STAGES) for k in SEEDS]


key, name = v1.key, v1.name


def plan(job, dt=DT):
    tau, spread, lock = VARIANTS[job['variant']]
    settings = dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34, cavity_ligand='compartment',
                    cavity_ligand_decay=0., commit_strength=STRENGTH, commit_threshold=THRESHOLD, commit_time=tau,
                    commit_spread=spread, commit_lock_nanog=lock)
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
    out['G1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    lines = base.baselines(obs)
    stats['baseline_effect_mae'] = {k: base.mae(v, obs) for k, v in lines.items()}
    hours = stats['baseline_effect_mae']['duration']
    done = {v: all(base.complete(get(v, stage, s)) for stage in (None, *STAGES) for s in SEEDS) for v in VARIANTS}
    stats['done'] = done
    pred = {}
    for v in VARIANTS:
        if not done[v]:
            continue
        rows = {}
        for stage in STAGES:
            start, end = get(v, None, SEEDS[0])['windows'][stage]
            c = [high(get(v, None, s), end) for s in SEEDS]
            t = [high(get(v, stage, s), end) for s in SEEDS]
            rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t,
                               undecided_at_start=mean([base.fractions(get(v, None, s), start)[2] for s in SEEDS]))
            if stage in LITTERS:
                rows[stage].update(control_error=mean(c) - obs[stage]['control'], treated_error=mean(t) - obs[stage]['treated'],
                                   effect_error=mean(t) - mean(c) - obs[stage]['effect'])
        pred[v] = rows
        stats[f'effect_mae_{v}'] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        stats[f'gate_{v}'] = all(abs(rows[l][k]) <= MARGIN for l in LITTERS for k in ('control_error', 'treated_error', 'effect_error'))
        last = max(get(v, None, SEEDS[0])['marks'])
        stats[f'control_end_{v}'] = mean([high(get(v, None, s), last) for s in SEEDS])
    stats['predictions'] = pred
    r3 = [l for l in LITTERS if LITTERS[l][0] == 'R3']
    partial = lambda v, l: pred[v][l]['control'] + .05 < pred[v][l]['treated'] < .95
    if all(done.values()):
        out['G2'] = all(abs(stats[f'control_end_{v}'] - REFERENCE_CONTROL) <= .05 for v in VARIANTS)
        out['G5'] = any(stats[f'gate_{v}'] for v in VARIANTS)
        errors = []
        for l in LITTERS:                                  # variant chosen without litter l, then used to predict it
            rest = [m for m in LITTERS if m != l]
            best = min(VARIANTS, key=lambda v: sum((pred[v][m]['effect'] - obs[m]['effect'])**2 for m in rest))
            errors.append(abs(pred[best][l]['effect'] - obs[l]['effect']))
            stats.setdefault('chosen_without', {})[l] = best
        stats['effect_mae_chosen'] = mean(errors)
        out['G7'] = stats['effect_mae_chosen'] < hours
        out['G8'] = all(partial(v, l) for v in VARIANTS for l in r3)
    if 's15' in pred:
        out['G3'] = stats['effect_mae_s15'] < hours
        out['G4'] = stats['effect_mae_s15'] < BEST_WITHOUT_SPREAD
        out['G9'] = pred['s15'][MID]['treated'] < .95
        out['G12'] = pred['s15']['late_R6']['effect'] < .15
    if 's07' in pred:
        out['G6'] = stats['effect_mae_s07'] < BEST_WITHOUT_SPREAD
    if 's15' in pred and 's15n' in pred:
        out['G10'] = pred['s15'][EARLY]['undecided_at_start'] - pred['s15n'][EARLY]['undecided_at_start'] >= .2
        out['G11'] = all(abs(pred['s15n'][l]['treated'] - pred['s15'][l]['treated']) <= .05 for l in LITTERS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(v1.__file__), Path(base.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', PROTOCOL, ROOT / 'tests/test_commitment_memory.py',
             ROOT / 'tests/test_commitment_graded.py', ROOT / 'tests/test_commitment_graded_study.py', ROOT / 'tests/test_body_closing.py',
             ROOT / 'tests/test_signal_treatment.py', ROOT / 'benchmarks/stage_response/README.md', VERIFIER,
             base.DATA / 'calibration_embryos.json', base.DATA / 'split.json']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, variants=VARIANTS,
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
    job = dict(variant='s15n', stage=kind, seed=1316)
    out = summarize(job, *simulate(job, dt=.5), dt=.5)
    return kind, json.loads(json.dumps(out))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5, the variant with every option on, control and
    every stage, through summary and scoring (its runs stand in for all variants).  No model outcome printed."""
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
    assert all('nanog' in m for v in made.values() for m in v['memory'])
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
