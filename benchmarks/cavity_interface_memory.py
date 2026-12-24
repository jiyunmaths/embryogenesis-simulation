"""Cavity-interface memory: do cells that line the cavity keep and pass on a challenged fate like other cells?

Protocol: docs/cavity_interface_memory_protocol.md.  Reference model on one clock with the pump-capacity limit (early
cavity) and division to 128 cells.  One cell at a time is challenged for 4 units from t = 18.625 (80 cells): a
GATA6-high cell has its signal blocked, a NANOG-high cell has it boosted; the signal is then restored, the cell
divides, and its descendants are followed to t = 30.  Targets come from the control of the same history by a fixed
rule, one per fate in each class present:

    lining   touches the cavity, not inner          also run with replay: after the pulse the lineage reads the
    inner    flagged inner by the model                control run's ligand level instead of its own surroundings
    outer    neither

One sham run replays the control input to an unchallenged lineage.  GPU energy gradient (declared).
Commands: check, register, run, score.
"""
import argparse, json, os, time, traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from benchmarks import single_cell_challenge as sc
from benchmarks import control_split as cs
from embryo import live_cavity as lc
from embryo import reference_model as rm

base, ROOT = sc.base, sc.ROOT
STUDY = 'cavity-interface-memory-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/cavity_interface_memory_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-10-claude-cavity-interface-memory-verify.py'
SEEDS, DT = rm.HISTORIES, rm.STEP
MODEL = dict(extra_division_rounds=1, time_unit_s=5760., pump_capacity_um3_s=4.813, activate=9.125)
START, STOP, END, REST = 18.625, 22.625, 30., .5
PULSE = dict(block=(0., 0.), boost=(1., 3.), sham=None)
CLASSES = ('lining', 'inner', 'outer')
FORECASTS = dict(M1=.65, M2=.80, M3=.40, M4=.85, M5=.80, M6=.70, M7=.60, M8=.80, M9=.75, M10=.80)


def name(job):
    if job['target'] is None:
        return f"control-{job['seed']}"
    return f"{job['target']}-{job['kind']}{'-replay' if job['replay'] else ''}-{job['seed']}"


def replay_rows(control, target, stop):
    """(address, step end, level) for the target's lineage on every step after the pulse, from the control run."""
    return tuple((a, row['t'], v) for row in control['raw'] if row['t'] > stop + 1e-9
                 for a, v in zip(row['addresses'], row['raw']) if a.startswith(target) or target.startswith(a))


def settings(job, control=None, start=START, stop=STOP):
    out = dict(MODEL)
    if job['target'] is None:
        return out
    if PULSE[job['kind']] is not None:
        out.update(signal_treatment=((start, stop, *PULSE[job['kind']]),), signal_treatment_cells=(job['target'],))
    if job['replay']:
        out['signal_replay'] = replay_rows(control, job['target'], stop)
    return out


def simulate(job, control=None, dt=DT, end=END, start=START, stop=STOP, **override):
    import torch
    torch.set_num_threads(1)
    dev = cs.device()
    model = rm.model(job['seed'], dt=dt, end=end, gradient_device=dev, **{**settings(job, control, start, stop), **override})
    try:
        return model.run(), model, None, dev
    except Exception as error:
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, end=END, start=START, stop=STOP):
    marks = [start, stop, end]
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in marks)
    unit = model.p.water_pl() if callable(model.p.water_pl) else model.p.water_pl
    memory = {round(m['t'], 6): m['memory'] for m in model.commit_trace}
    lining = {round(r['t'], 6): sorted({c for b in r['bodies'] for c in b['cells']}) for r in model.body_trace}
    out = dict(job=job, device=dev, reached=snapshots[-1]['t'] if snapshots else None, planned_end=end, marks=marks,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'],
                           memory=memory.get(round(s['t'], 6)), lining=lining.get(round(s['t'], 6), [])) for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], n=len(s['labels']), counts=[s['labels'].count(x) for x in (1, -1, 0)],
                             water_pl=s['water'] * unit, share=s['share']) for s in snapshots])
    if job['target'] is None:
        out['raw'] = [r for r in model.raw_trace if r['t'] > stop + 1e-9]
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], counts=last['counts']), opens=sum(e['event'] == 'open' for e in events),
               ledger=result['lens_ledger_pl'], status=result['lens_status'],
               envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))
    return out


def classes(snap):
    """{address: class} at one snapshot of a control."""
    lining = set(str(x) for x in snap['lining'])
    return {a: 'inner' if inner else 'lining' if a in lining else 'outer' for a, inner in zip(snap['addresses'], snap['inner'])}


def targets(control, seed, start=START, stop=STOP, schedule_seed=None):
    """One cell per fate in each class present: decided at the pulse start, not yet divided, dividing at least REST
    after the pulse ends; first by address.  Lining targets are run a second time with replay."""
    if not base.complete(control):
        return []
    when = sc.division_times(schedule_seed or seed)
    snap = base.at(control['cells'], start)
    kind = classes(snap)
    out = []
    for cls in CLASSES:
        for label, pulse in ((-1, 'block'), (1, 'boost')):
            able = sorted(a for a, lab in zip(snap['addresses'], snap['labels'])
                          if lab == label and kind[a] == cls and when.get(a, -1.) >= stop + REST)
            if able:
                out.append(dict(seed=seed, target=able[0], kind=pulse, cls=cls, replay=False))
                if cls == 'lining':
                    out.append(dict(seed=seed, target=able[0], kind=pulse, cls=cls, replay=True))
    return out


def sham(chosen):
    """The sham job: replay without a pulse on the first lining block target of the first history that has one."""
    first = next((t for t in chosen if t['cls'] == 'lining' and t['kind'] == 'block' and not t['replay']), None)
    return [dict(first, kind='sham', replay=True)] if first else []


def task(job):
    begin = time.monotonic()
    control = json.loads((OUT / 'runs' / f"control-{job['seed']}.json").read_text()) if job['target'] and job['replay'] else None
    out = summarize(job, *simulate(job, control))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def measure(run, control):
    m = sc.measure(run, control)
    m.update(cls=run['job']['cls'], replay=run['job']['replay'])
    m['category'] = 'resisted' if not m['changed'] else 'held' if m['held'] else 'recovered' if m['reverted'] else 'split'
    return m


def measure_sham(run, control):
    a = run['job']['target']
    same = []
    for t in run['marks'][1:]:
        r, c = base.at(run['cells'], t), base.at(control['cells'], t)
        same.append([r['labels'][i] for i in sc.lineage(r, a)] == [c['labels'][i] for i in sc.lineage(c, a)])
    return dict(seed=run['job']['seed'], target=a, same_at_stop=same[0], same_at_end=same[1])


def pid(r):
    return r['job']['seed'], r['job']['target'], r['job']['kind'], r['job']['replay']


def score(controls, runs, planned=None):
    out, stats = dict.fromkeys(FORECASTS), {}
    fine = {k: base.complete(controls.get(k)) for k in SEEDS}
    if planned is None:
        planned = [t for k in SEEDS for t in targets(controls.get(k), k)]
        planned += sham(planned)
    got = {pid(r): r for r in runs}
    ident = lambda t: (t['seed'], t['target'], t['kind'], t['replay'])
    done = [got[ident(t)] for t in planned if base.complete(got.get(ident(t)))]
    stats.update(controls_complete=sum(fine.values()), planned=len(planned), complete=len(done),
                 incomplete=sorted(name(t) for t in planned if not base.complete(got.get(ident(t)))))
    out['M1'] = all(fine.values()) and len(planned) > 0 and len(done) == len(planned)
    real = [t for t in planned if t['kind'] != 'sham']
    have = lambda k, cls, kind=None: any(t['seed'] == k and t['cls'] == cls and (kind is None or t['kind'] == kind) for t in real)
    if all(fine.values()):
        stats['class_counts'] = {k: {c: list(classes(base.at(controls[k]['cells'], controls[k]['marks'][0])).values()).count(c) for c in CLASSES} for k in SEEDS}
        stats['targets_by_class'] = {c: sum(t['cls'] == c and not t['replay'] for t in real) for c in CLASSES}
        out['M2'] = all(have(k, 'lining', 'block') and have(k, 'lining', 'boost') for k in SEEDS)
        out['M3'] = sum(have(k, 'inner') for k in SEEDS) >= 3
    rows = [measure(r, controls[r['job']['seed']]) for r in done if r['job']['kind'] != 'sham']
    shams = [measure_sham(r, controls[r['job']['seed']]) for r in done if r['job']['kind'] == 'sham']
    stats.update(rows=rows, sham=shams)
    if out['M1']:
        native = [r for r in rows if not r['replay']]
        boost, block = [r for r in native if r['kind'] == 'boost'], [r for r in native if r['kind'] == 'block']
        stats['by_class'] = {c: {k: [r['category'] for r in native if r['cls'] == c and r['kind'] == k] for k in ('block', 'boost')} for c in CLASSES}
        if boost:
            out['M4'] = all(r['changed'] for r in boost)
            moved = [r for r in boost if r['changed']]
            if moved:
                out['M5'] = sum(r['category'] == 'held' for r in moved) >= .9 * len(moved)
        moved = [r for r in block if r['changed']]
        if moved:
            out['M6'] = not any(r['category'] == 'held' for r in moved)
        firm = [r for r in block if r['memory_at_start'] is not None and r['memory_at_start'] >= .8]
        soft = [r for r in block if r['memory_at_start'] is not None and r['memory_at_start'] < .6]
        if firm or soft:
            out['M7'] = not any(r['changed'] for r in firm) and all(r['changed'] for r in soft)
        pairs = [(a, b) for a in native for b in rows if b['replay'] and (a['seed'], a['target'], a['kind']) == (b['seed'], b['target'], b['kind'])]
        stats['pairs'] = [dict(seed=a['seed'], target=a['target'], kind=a['kind'], native=a['category'], replay=b['category']) for a, b in pairs]
        if pairs:
            out['M8'] = all(a['category'] == b['category'] for a, b in pairs)
        if shams:
            out['M9'] = all(s['same_at_stop'] and s['same_at_end'] for s in shams)
        out['M10'] = sum(r['bystanders'] == 0 for r in rows) >= .9 * len(rows)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(sc.__file__), Path(cs.__file__), Path(base.__file__), Path(rm.__file__), ROOT / 'embryo/live_cavity.py',
             ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py',
             PROTOCOL, VERIFIER, ROOT / 'tests/test_cavity_interface_memory_study.py', ROOT / 'tests/test_signal_replay.py',
             ROOT / 'tests/test_pump_capacity.py']
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if OUT.exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py', 'embryo/reference_model.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, model=MODEL, reference=rm.SETTINGS,
        pulse=dict(start=START, stop=STOP, end=END, rest=REST, kinds=PULSE), pins=pins()), indent=1))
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
    controls, runs = load()
    summary = score(controls, runs, json.loads((OUT / 'targets.json').read_text()) if (OUT / 'targets.json').exists() else None)
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    if json.loads((OUT / 'registration.json').read_text())['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, dict(seed=k, target=None, kind=None, replay=False)) for k in SEEDS]):
            print('finished', *future.result(), flush=True)
        controls, _ = load()
        chosen = [t for k in SEEDS for t in targets(controls.get(k), k)]
        chosen += sham(chosen)
        (OUT / 'targets.json').write_text(json.dumps(chosen, indent=1))
        print('targets', len(chosen), flush=True)
        for future in as_completed([pool.submit(task, j) for j in chosen]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


CHECK = dict(dt=.5, end=26., start=18.5, stop=22.5, activate=9.5)


def check_one(args):
    job, control = args
    kw = {k: CHECK[k] for k in ('end', 'start', 'stop')}
    return json.loads(json.dumps(summarize(job, *simulate(job, control, **CHECK), **kw)))


def cmd_check():
    """History 1316 at step 0.5 to t = 26: control, then its targets with replay and the sham, on the GPU, through
    target choice, measurement and scoring.  No outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    with ProcessPoolExecutor(1) as pool:
        control = pool.submit(check_one, (dict(seed=1316, target=None, kind=None, replay=False), None)).result()
    assert 'error' not in control, control.get('error', '')[:400]
    assert control['raw'] and base.at(control['cells'], 18.5)['lining'], 'the control recorded no replay input or no lining cells'
    chosen = targets(control, 1316, 18.5, 22.5)
    chosen += sham(chosen)
    print('control finished on', control['device'], '| targets chosen:', len(chosen), '| replay runs:', sum(t['replay'] for t in chosen))
    assert any(t['replay'] for t in chosen), 'no lining target in the check history'
    with ProcessPoolExecutor(4) as pool:
        made = list(pool.map(check_one, [(t, control) for t in chosen]))
    assert all('error' not in r for r in made), [r.get('error', '')[:300] for r in made]
    controls = {k: control for k in SEEDS}
    planned = [dict(t, seed=k) for k in SEEDS for t in chosen]
    runs = [dict(r, job=dict(r['job'], seed=k)) for k in SEEDS for r in made]
    result = score(controls, runs, planned)
    assert result['outcomes']['M1'] is not None and result['stats']['rows']
    print(f'check completed in {time.monotonic() - begin:.1f} s (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    cmd_run(args.workers) if args.cmd == 'run' else dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()
