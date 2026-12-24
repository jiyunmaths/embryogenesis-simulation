"""Gain stage-response study: does the coupled model keep its graded stage response when the sensing gain is raised to
1.30, the setting at which control-split-v1 gave the embryo-like untreated split?

Protocol: docs/gain_stage_response_protocol.md.  One variant (g130: w15 commitment, sensing gain 1.30 from t = 0), with
a control and a complete block for the four Saiz calibration litters and two later stages (frozen predictions only).
Stage map, windows, reading rule, observations and baselines are those of saiz-coupled-calibration-v1 and
commitment-memory (imported from their pinned runners).  The w15 results at gain 1 come from commitment-graded-v1.
The energy gradient runs on a GPU through `gradient_device` (declared in the protocol).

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

base = v1.base
ROOT = v1.ROOT
STUDY = 'gain-stage-response-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
GRADED = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-graded-v1/summary.json')
PROTOCOL = ROOT / 'docs/gain_stage_response_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-gain-stage-response-verify.py'
SEEDS, DT, FAR, MARGIN = base.SEEDS, base.DT, base.FAR, base.MARGIN
LITTERS, LATE, STAGES, window = v1.LITTERS, v1.LATE, v1.STAGES, v1.window
GAIN = 1.30
COMMON = cs.COMMON                                   # w15 commitment and the coupled settings of control-split-v1
W15_EFFECT_MAE, W15_CONTROL_MAE = .07216825043928854, .09785373644069298     # commitment-graded-v1, gain 1
FORECASTS = dict(R1=.85, R2=.80, R3=.60, R4=.35, R5=.65, R6=.75, R7=.80, R8=.03, R9=.45, R10=.70)


def jobs():
    return [dict(stage=s, seed=k) for s in (None, *STAGES) for k in SEEDS]


def key(job):
    return job['stage'], job['seed']


def name(job):
    return f"{job['stage'] or 'control'}-{job['seed']}"


def plan(job, dt=DT):
    gain = (0., FAR, GAIN, 0.)
    if job['stage'] is None:
        marks = sorted({t for s in STAGES for t in window(s, dt)})
        return {**COMMON, 'signal_treatment': (gain,)}, marks[-1], marks
    start, end = window(job['stage'], dt)
    return {**COMMON, 'signal_treatment': ((start, FAR, 0., 0.), gain)}, end, [start, end]     # the first matching window acts


def simulate(job, dt=DT):
    from embryo import live_cavity as lc
    from embryo import pocket_body as pb
    import torch
    torch.set_num_threads(1)
    settings, end, _ = plan(job, dt)
    dev = cs.device()
    model = pb.BodyCavity(lc.LiveCavityParams.lens(seed=job['seed'], dt=dt, end=end, gradient_device=dev, **settings))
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


def score(table, obs=None):
    obs = obs or base.observed()
    out, stats = dict.fromkeys(FORECASTS), dict(observed=obs)
    mean = lambda x: sum(x) / len(x)
    high = lambda r, t: base.fractions(r, t)[0]
    stats['complete'] = sum(base.complete(r) for r in table.values())
    stats['incomplete'] = sorted(f"{k[0] or 'control'}-{k[1]}" for k, r in table.items() if not base.complete(r))
    stats['total'] = len(jobs())
    out['R1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    stats['baseline_effect_mae'] = {k: base.mae(v, obs) for k, v in base.baselines(obs).items()}
    stats['w15'] = dict(effect_mae=W15_EFFECT_MAE, control_mae=W15_CONTROL_MAE)
    if not out['R1']:
        return dict(stats=stats, outcomes=out, brier=(FORECASTS['R1'] - 0.)**2, scored=1, held=0)
    rows = {}
    for stage in STAGES:
        start, end = table[None, SEEDS[0]]['windows'][stage]
        c = [high(table[None, s], end) for s in SEEDS]
        t = [high(table[stage, s], end) for s in SEEDS]
        rows[stage] = dict(control=mean(c), treated=mean(t), effect=mean(t) - mean(c), control_by_history=c, treated_by_history=t,
                           undecided_at_start=mean([base.fractions(table[None, s], start)[2] for s in SEEDS]))
        if stage in LITTERS:
            rows[stage].update(control_error=mean(c) - obs[stage]['control'], treated_error=mean(t) - obs[stage]['treated'],
                               effect_error=mean(t) - mean(c) - obs[stage]['effect'])
    stats['predictions'] = rows
    stats['effect_mae'] = base.mae({l: rows[l]['effect'] for l in LITTERS}, obs)
    stats['control_mae'] = mean([abs(rows[l]['control_error']) for l in LITTERS])
    stats['gate'] = all(abs(rows[l][k]) <= MARGIN for l in LITTERS for k in ('control_error', 'treated_error', 'effect_error'))
    out['R2'] = all(.40 <= rows[l]['control'] <= .46 for l in LITTERS)
    out['R3'] = stats['effect_mae'] < stats['baseline_effect_mae']['duration']
    out['R4'] = stats['effect_mae'] < W15_EFFECT_MAE
    out['R5'] = all(rows[l]['control'] + .05 <= rows[l]['treated'] <= .95 for l in ('032514_R4', '051514_R3'))
    out['R6'] = rows['041114_R5']['treated'] >= .95
    out['R7'] = stats['control_mae'] < W15_CONTROL_MAE
    out['R8'] = stats['gate']
    out['R9'] = abs(rows['072814_R3P']['effect_error']) <= .10
    out['R10'] = rows['late_R6']['effect'] < .15
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in out.items()) / len(out)
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(out), held=sum((FORECASTS[k] >= .5) == v for k, v in out.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_gain_stage_response_study.py', ROOT / 'tests/test_power_cell_batch.py',
             ROOT / 'tests/test_signal_treatment.py', GRADED, base.DATA / 'calibration_embryos.json', base.DATA / 'split.json']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    graded = json.loads(GRADED.read_text())['stats']
    pred = graded['predictions']['w15']
    assert abs(graded['effect_mae_w15'] - W15_EFFECT_MAE) < 1e-15
    assert abs(sum(abs(pred[l]['control_error']) for l in LITTERS) / len(LITTERS) - W15_CONTROL_MAE) < 1e-12
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, gain=GAIN, common=COMMON,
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
    job = dict(stage=kind, seed=1316)
    return kind, json.loads(json.dumps(summarize(job, *simulate(job, dt=.5), dt=.5)))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5, control and every stage in full, on the GPU,
    through summary and scoring (its runs stand in for all five histories).  No model outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = [None, *STAGES]
    with ProcessPoolExecutor(4) as pool:
        made = dict(pool.map(check_one, kinds))
    for kind, out in made.items():
        print(kind or 'control', 'finished on ' + out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    result = score({key(j): made[j['stage']] for j in jobs()})
    assert result['outcomes']['R1'] and all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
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
