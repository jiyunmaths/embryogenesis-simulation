"""Emergent-commitment study: identical rules for every cell, with the commitment memory diluted at division.

Protocol: docs/emergent_commitment_protocol.md.  The reference model assigns each cell its own commitment time.  Here
every cell has the same memory time (spread 0) and a daughter starts with a share of its mother's memory, so cells
that divide later commit later.

    d50t8     memory halved at division, time 8
    d100t8    memory reset at division, time 8
    d100t12   memory reset at division, time 12

each with a control and a complete block for the four Saiz calibration litters and two later stages (frozen
predictions only).  Comparison arms already run: identical rules without dilution (commitment-memory-v2, time 8)
and the assigned spread (commitment-graded-v1, w15).  GPU energy gradient (declared).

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
from benchmarks import control_split as cs
from embryo import reference_model as rm

base = v1.base
ROOT = v1.ROOT
STUDY = 'emergent-commitment-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/emergent_commitment_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-emergent-commitment-verify.py'
SEEDS, DT, FAR, MARGIN = rm.HISTORIES, rm.STEP, base.FAR, base.MARGIN
LITTERS, STAGES, window = v1.LITTERS, v1.STAGES, v1.window
LATE_PAIR = ('032514_R4', '051514_R3')                       # the two litters treated from about 80 cells
VARIANTS = dict(d50t8=dict(commit_dilution=.5, commit_time=8.), d100t8=dict(commit_dilution=1., commit_time=8.),
                d100t12=dict(commit_dilution=1., commit_time=12.))
SAME = dict(commit_spread=0.)                                # identical rules for every cell
NO_SPREAD_MAE, W15_MAE = .1443146294506835, .07216825043928854
FORECASTS = dict(E1=.85, E2=.65, E3=.60, E4=.65, E5=.65, E6=.40, E7=.80, E8=.70, E9=.15, E10=.40)


def jobs():
    return [dict(variant=v, stage=s, seed=k) for v in VARIANTS for s in (None, *STAGES) for k in SEEDS]


def key(job):
    return job['variant'], job['stage'], job['seed']


def name(job):
    return f"{job['variant']}-{job['stage'] or 'control'}-{job['seed']}"


def plan(job, dt=DT):
    settings = {**SAME, **VARIANTS[job['variant']]}
    if job['stage'] is None:
        marks = sorted({t for s in STAGES for t in window(s, dt)})
        return settings, marks[-1], marks
    start, end = window(job['stage'], dt)
    return {**settings, 'signal_treatment': ((start, FAR, 0., 0.),)}, end, [start, end]


def simulate(job, dt=DT):
    import torch
    torch.set_num_threads(1)
    settings, end, _ = plan(job, dt)
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=end, gradient_device=dev, **settings)
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, dt=DT):
    _, end, marks = plan(job, dt)
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=end, marks=marks,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner']) for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], counts=[s['labels'].count(x) for x in (1, -1, 0)]) for s in snapshots],
               windows={s: list(window(s, dt)) for s in STAGES})
    if job['stage'] is None:                                 # per-cell memory of the untreated run, for commitment times
        memory = {round(m['t'], 6): m['memory'] for m in model.commit_trace}
        out['trace'] = [dict(t=s['t'], addresses=s['addresses'], memory=memory.get(round(s['t'], 6))) for s in snapshots]
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], counts=last['counts']), opens=sum(e['event'] == 'open' for e in events),
               ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def commit_times(run):
    """For each GATA6-high cell of the last snapshot: (4-cell founder, time from which its lineage's memory stays at
    or above one half), or None for the time if it never does."""
    last = run['cells'][-1]
    out = []
    for address, label in zip(last['addresses'], last['labels']):
        if label != -1:
            continue
        when = None
        for row in run['trace']:
            if row['memory'] is None:
                continue
            hit = [m for a, m in zip(row['addresses'], row['memory']) if address.startswith(a)]
            if len(hit) != 1:
                continue
            if hit[0] < .5:
                when = None
            elif when is None:
                when = row['t']
        out.append((address[:2], when))
    return out


def spreads(pairs):
    """(standard deviation over cells, root mean within-founder variance, number never committed)."""
    done = [(c, t) for c, t in pairs if t is not None]
    if len(done) < 2:
        return None, None, len(pairs) - len(done)
    sd = lambda v: (sum((x - sum(v) / len(v))**2 for x in v) / len(v))**.5
    groups = {}
    for c, t in done:
        groups.setdefault(c, []).append(t)
    within = (sum(sd(v)**2 for v in groups.values()) / len(groups))**.5
    return sd([t for _, t in done]), within, len(pairs) - len(done)


def score(table, obs=None):
    obs = obs or base.observed()
    out, stats = dict.fromkeys(FORECASTS), dict(observed=obs)
    mean = lambda x: sum(x) / len(x)
    high = lambda r, t: base.fractions(r, t)[0]
    stats['complete'] = sum(base.complete(r) for r in table.values())
    stats['incomplete'] = sorted(name(j) for j in jobs() if not base.complete(table.get(key(j))))
    stats['total'] = len(jobs())
    out['E1'] = stats['complete'] == len(jobs())
    stats['baseline_effect_mae'] = {k: base.mae(v, obs) for k, v in base.baselines(obs).items()}
    stats['earlier'] = dict(identical_no_dilution=NO_SPREAD_MAE, assigned_spread=W15_MAE)
    done = {v: all(base.complete(table.get((v, s, k))) for s in (None, *STAGES) for k in SEEDS) for v in VARIANTS}
    stats['done'] = done
    pred, spread, effect = {}, {}, {}
    for v in VARIANTS:
        if not done[v]:
            continue
        rows = {}
        for stage in STAGES:
            start, end = table[v, None, SEEDS[0]]['windows'][stage]
            c = [high(table[v, None, k], end) for k in SEEDS]
            t = [high(table[v, stage, k], end) for k in SEEDS]
            rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t,
                               undecided_at_start=mean([base.fractions(table[v, None, k], start)[2] for k in SEEDS]),
                               undecided_at_end=mean([base.fractions(table[v, None, k], end)[2] for k in SEEDS]))
            if stage in LITTERS:
                rows[stage].update(control_error=mean(c) - obs[stage]['control'], treated_error=mean(t) - obs[stage]['treated'],
                                   effect_error=mean(t) - mean(c) - obs[stage]['effect'])
        pred[v] = rows
        effect[v] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
        per = [spreads(commit_times(table[v, None, k])) for k in SEEDS]
        spread[v] = dict(sd=[p[0] for p in per], within=[p[1] for p in per], never=[p[2] for p in per])
    stats.update(predictions=pred, effect_mae=effect, commit_spread=spread)
    avg = lambda v: mean([x for x in v if x is not None]) if any(x is not None for x in v) else 0.
    if done['d100t8']:
        out['E2'] = avg(spread['d100t8']['sd']) >= 1.5
        out['E4'] = all(pred['d100t8'][l]['control'] + .05 <= pred['d100t8'][l]['treated'] <= .95 for l in LATE_PAIR)
        out['E5'] = effect['d100t8'] < NO_SPREAD_MAE
    if done['d50t8']:
        out['E3'] = avg(spread['d50t8']['within']) >= 1.
    if all(done.values()):
        out['E6'] = min(effect.values()) <= W15_MAE + .03
        out['E7'] = all(pred[v]['041114_R5']['treated'] >= .95 for v in VARIANTS)
        out['E8'] = all(abs(pred[v][l]['control'] - .494) <= .05 for v in VARIANTS for l in LITTERS)
        out['E9'] = any(pred[v][l]['undecided_at_end'] >= .02 for v in VARIANTS for l in LITTERS)
    if done['d100t8'] and done['d100t12']:
        out['E10'] = effect['d100t12'] < effect['d100t8']
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), Path(rm.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_emergent_commitment_study.py', ROOT / 'tests/test_commitment_dilution.py',
             ROOT / 'tests/test_reference_model.py', base.DATA / 'calibration_embryos.json', base.DATA / 'split.json']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, variants=VARIANTS, same=SAME,
        reference=rm.SETTINGS, windows={s: window(s) for s in STAGES}, jobs=len(jobs()), pins=pins()), indent=1))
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


def check_one(job):
    return key(job), json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), dt=.5)))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5, one variant, control and every stage in full,
    on the GPU, through summary and scoring (its runs stand in for all variants and histories).  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = [dict(variant='d50t8', stage=s, seed=1316) for s in (None, *STAGES)]
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, kinds))
    for (_, s, _), out in made.items():
        print(s or 'control', 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    assert all(row['memory'] is not None for row in made['d50t8', None, 1316]['trace'][1:])
    result = score({key(j): made['d50t8', j['stage'], 1316] for j in jobs()})
    assert result['outcomes']['E1'] and all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
