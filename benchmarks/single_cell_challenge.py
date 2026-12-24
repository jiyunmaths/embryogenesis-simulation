"""Single-cell challenge: do fates belong to the cells and pass to both daughters?

Protocol: docs/single_cell_challenge_protocol.md.  Reference model on one clock (early cavity) with division to 128
cells.  In each history one cell at a time is challenged for 4 units from t = 18.625 (80 cells) while every other cell
is untreated: a GATA6-high cell has its signal blocked, a NANOG-high cell has its signal boosted.  The signal is then
restored and the cell divides; both daughters are followed to t = 34.5.  Targets are chosen from the control run of
the same history by a fixed rule.  GPU energy gradient (declared).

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
from embryo import live_cavity as lc
from embryo import reference_model as rm

base = v1.base
ROOT = v1.ROOT
STUDY = 'single-cell-challenge-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/single_cell_challenge_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-single-cell-challenge-verify.py'
SEEDS, DT, END = rm.HISTORIES, rm.STEP, rm.END
MODEL = dict(extra_division_rounds=1, time_unit_s=5760., membrane_lp_um_s_pa=.9e-6 / 8.6, activate=9.125)
START, STOP = 18.625, 22.625
REST = .5                                                    # a target divides at least this long after the pulse ends
PER_FATE = 2
PULSE = dict(block=(0., 0.), boost=(1., 3.))                 # (gain, offset) on the cell's signal reading
FORECASTS = dict(C1=.60, C2=.75, C3=.65, C4=.80, C5=.55, C6=.55, C7=.85, C8=.65, C9=.70, C10=.75)


def name(job):
    return f"{job['target'] or 'control'}-{job['seed']}"


def settings(job, start=START, stop=STOP):
    if job['target'] is None:
        return dict(MODEL)
    return {**MODEL, 'signal_treatment': ((start, stop, *PULSE[job['kind']]),), 'signal_treatment_cells': (job['target'],)}


def simulate(job, dt=DT, end=END, start=START, stop=STOP, **override):
    import torch
    torch.set_num_threads(1)
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=end, gradient_device=dev, **{**settings(job, start, stop), **override})
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, end=END, start=START, stop=STOP):
    marks = [start, stop, end]
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    unit = model.p.water_pl() if callable(model.p.water_pl) else model.p.water_pl
    memory = {round(m['t'], 6): m['memory'] for m in model.commit_trace}
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=end, marks=marks,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'],
                           memory=memory.get(round(s['t'], 6))) for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], n=len(s['labels']), counts=[s['labels'].count(x) for x in (1, -1, 0)],
                             water_pl=s['water'] * unit, share=s['share']) for s in snapshots])
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], counts=last['counts']), opens=sum(e['event'] == 'open' for e in events),
               ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def division_times(seed):
    _, schedule = lc.division_schedule(seed, 1)
    return {a: t for t, (_, group) in schedule.items() for a in group}


def targets(control, seed, start=START, stop=STOP):
    """Up to PER_FATE cells of each fate from the control run at the pulse start: decided, not yet divided, dividing at
    least REST after the pulse ends; inner cells first, then by address."""
    if not base.complete(control):
        return []
    when = division_times(seed)
    snap = base.at(control['cells'], start)
    out = []
    for label, kind in ((-1, 'block'), (1, 'boost')):
        able = sorted((not inner, a) for a, lab, inner in zip(snap['addresses'], snap['labels'], snap['inner'])
                      if lab == label and when.get(a, -1.) >= stop + REST)
        out += [dict(seed=seed, target=a, kind=kind) for _, a in able[:PER_FATE]]
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def lineage(snap, address):
    return [i for i, a in enumerate(snap['addresses']) if a.startswith(address) or address.startswith(a)]


def measure(run, control):
    """One challenged run against the control of its history."""
    a, kind = run['job']['target'], run['job']['kind']
    start, stop, end = run['marks']
    rs, cs_ = base.at(run['cells'], stop), base.at(control['cells'], stop)
    re, ce = base.at(run['cells'], end), base.at(control['cells'], end)
    c0 = base.at(control['cells'], start)
    i, j = lineage(rs, a)[0], lineage(cs_, a)[0]
    now, was = rs['labels'][i], cs_['labels'][j]
    kids = [re['labels'][k] for k in lineage(re, a)]
    kids_control = [ce['labels'][k] for k in lineage(ce, a)]
    there = dict(zip(ce['addresses'], ce['labels']))
    bystanders = sum(lab != there.get(x) for x, lab in zip(re['addresses'], re['labels']) if not x.startswith(a))
    m0 = c0['memory'][lineage(c0, a)[0]] if c0['memory'] else None
    g_run, g_control = rs['state'][i][1], cs_['state'][j][1]
    return dict(seed=run['job']['seed'], target=a, kind=kind, inner=bool(c0['inner'][lineage(c0, a)[0]]), memory_at_start=m0,
                label_control=was, label_at_stop=now, changed=now != was, gata6_ratio=g_run / g_control,
                nanog_ratio=rs['state'][i][0] / cs_['state'][j][0], daughters=kids, daughters_control=kids_control,
                descendants=len(kids), agree=len(set(kids)) == 1, held=now != was and all(k == now for k in kids),
                reverted=kids == kids_control, bystanders=bystanders,
                water_ratio=run['history'][-1]['water_pl'] / control['history'][-1]['water_pl'])


def score(controls, runs):
    """controls: {seed: run}; runs: list of challenged runs (complete or not)."""
    out, stats = dict.fromkeys(FORECASTS), {}
    fine = {k: base.complete(controls.get(k)) for k in SEEDS}
    planned = [t for k in SEEDS for t in targets(controls.get(k), k, *((controls[k]['marks'][0], controls[k]['marks'][1]) if controls.get(k) else ()))]
    got = {(r['job']['seed'], r['job']['target']): r for r in runs}
    done = [got[t['seed'], t['target']] for t in planned if base.complete(got.get((t['seed'], t['target'])))]
    stats.update(controls_complete=sum(fine.values()), planned=len(planned), complete=len(done),
                 incomplete=sorted(f"{t['target']}-{t['seed']}" for t in planned if not base.complete(got.get((t['seed'], t['target'])))))
    out['C1'] = all(fine.values()) and len(planned) > 0 and len(done) == len(planned)
    if all(fine.values()):
        last = [controls[k]['cells'][-1]['labels'] for k in SEEDS]
        stats['control_end'] = [dict(seed=k, cells=len(l), counts=[l.count(x) for x in (1, -1, 0)], water_pl=controls[k]['history'][-1]['water_pl']) for k, l in zip(SEEDS, last)]
        out['C10'] = all(len(l) == 128 and l.count(0) == 0 for l in last)
    rows = [measure(r, controls[r['job']['seed']]) for r in done]
    stats['rows'] = rows
    if out['C1']:
        block, boost = [r for r in rows if r['kind'] == 'block'], [r for r in rows if r['kind'] == 'boost']
        share = lambda v: sum(v) / len(v) if v else None
        stats.update(block=len(block), boost=len(boost), block_changed=sum(r['changed'] for r in block), boost_changed=sum(r['changed'] for r in boost),
                     block_held=sum(r['held'] for r in block), boost_held=sum(r['held'] for r in boost))
        if boost:
            out['C2'] = share([r['changed'] for r in boost]) >= .8
        if block:
            out['C3'] = 1 <= stats['block_changed'] and share([r['changed'] for r in block]) <= .6
            firm = [r for r in block if r['memory_at_start'] is not None and r['memory_at_start'] >= .5]
            stats['block_committed'] = len(firm)
            if firm:
                out['C4'] = not any(r['changed'] for r in firm)
        if stats['boost_changed']:
            out['C5'] = stats['boost_held'] >= .5 * stats['boost_changed']
        if stats['block_changed']:
            out['C6'] = stats['block_held'] >= .5 * stats['block_changed']
        out['C7'] = all(r['agree'] for r in rows)
        out['C8'] = share([r['bystanders'] <= 1 for r in rows]) >= .8
        out['C9'] = all(abs(r['water_ratio'] - 1.) <= .05 for r in rows)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(cs.__file__), Path(v1.__file__), Path(base.__file__), Path(rm.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'embryo/regulation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_single_cell_challenge_study.py', ROOT / 'tests/test_single_cell_treatment.py',
             ROOT / 'tests/test_extra_division.py', ROOT / 'tests/test_reference_model.py']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, model=MODEL, reference=rm.SETTINGS,
        pulse=dict(start=START, stop=STOP, rest=REST, per_fate=PER_FATE, kinds=PULSE), pins=pins()), indent=1))
    print('registered', STUDY)


def load():
    controls, runs = {}, []
    for path in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(path.read_text())
        if r['job']['target'] is None:
            controls[r['job']['seed']] = r
        else:
            runs.append(r)
    return controls, runs


def cmd_score():
    summary = score(*load())
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, dict(seed=k, target=None, kind=None)) for k in SEEDS]):
            print('finished', *future.result(), flush=True)
        controls, _ = load()
        chosen = [t for k in SEEDS for t in targets(controls.get(k), k)]
        (OUT / 'targets.json').write_text(json.dumps(chosen, indent=1))
        print('targets', len(chosen), flush=True)
        for future in as_completed([pool.submit(task, j) for j in chosen]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def check_one(job):
    args = dict(dt=.5, end=26., start=18.5, stop=22.5, activate=9.5)      # the pump onset must lie on the coarse grid
    kw = {k: args[k] for k in ('end', 'start', 'stop')}
    return json.loads(json.dumps(summarize(job, *simulate(job, **args), **kw)))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5 to t = 26, control then its targets, on the
    GPU, through target choice, measurement and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(1) as pool:                     # the GPU is only ever opened inside workers
        control = pool.submit(check_one, dict(seed=1316, target=None, kind=None)).result()
    assert 'error' not in control, control.get('error', '')[:400]
    global division_times
    plain = division_times
    division_times = lambda seed: plain(1316)
    chosen = targets(control, 1316, 18.5, 22.5)
    print('control finished on', control['device'], '| targets chosen:', len(chosen))
    assert chosen, 'no target met the rule in the check history'
    with ProcessPoolExecutor(4) as pool:
        made = list(pool.map(check_one, chosen))
    assert all('error' not in r for r in made), [r.get('error', '')[:300] for r in made]
    rows = [measure(r, control) for r in made]
    assert all(r['descendants'] == 2 and r['memory_at_start'] is not None for r in rows)
    result = score({k: control for k in SEEDS}, [dict(r, job=dict(r['job'], seed=k)) for k in SEEDS for r in made])
    assert result['outcomes']['C1'] and result['outcomes']['C10'] is not None and result['outcomes']['C7'] is not None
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
