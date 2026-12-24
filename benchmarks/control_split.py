"""Control-split study: what sets the untreated NANOG : GATA6 split of the coupled model, and does it move?

Protocol: docs/control_split_protocol.md.  Untreated embryos only, five histories at step 0.125 to t = 34.5, on the
live model with moving cells, lens-law water, the cavity as a pocket body and the best graded-commitment variant
(w15: memory time 8, spread 1.5).  Variants change one thing each:

    base                                         as commitment-graded-v1 w15 control
    g070 g085 g0925 g1075 g115 g130 g150         sensing gain (whole run) 0.70 ... 1.50
    x3                                           cell-cell ligand exchange x 3
    cue0                                         no first-cleavage cue

The energy gradient runs on a GPU through `gradient_device` (declared in the protocol); the base variant is compared
with the CPU runs of commitment-graded-v1.  No embryo data is read by this file.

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

ROOT = base.ROOT
STUDY = 'control-split-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
REFERENCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-graded-v1/runs')
PROTOCOL = ROOT / 'docs/control_split_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-control-split-verify.py'
SEEDS, DT, FAR, END = base.SEEDS, base.DT, base.FAR, 34.5
GAINS = dict(g070=.70, g085=.85, g0925=.925, base=1., g1075=1.075, g115=1.15, g130=1.30, g150=1.50)
VARIANTS = {**{k: (dict(signal_treatment=((0., FAR, g, 0.),)) if g != 1. else {}) for k, g in GAINS.items()},
            'x3': dict(ligand_exchange=3.), 'cue0': dict(cue=0.)}
COMMON = dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34, cavity_ligand='compartment',
              cavity_ligand_decay=0., commit_strength=3., commit_threshold=1., commit_time=8., commit_spread=1.5)
MARKS = (10., 16., 20., 24., 28., 32., END)
FORECASTS = dict(C1=.85, C2=.85, C3=.60, C4=.70, C5=.50, C6=.45, C7=.65, C8=.70, C9=.45, C10=.35)


def jobs():
    return [dict(variant=v, seed=k) for v in VARIANTS for k in SEEDS]


def key(job):
    return job['variant'], job['seed']


def name(job):
    return f"{job['variant']}-{job['seed']}"


def device():
    """The GTX 1080 Ti by name (torch and nvidia-smi order the cards differently); CONTROL_SPLIT_DEVICE overrides."""
    if os.environ.get('CONTROL_SPLIT_DEVICE'):
        return os.environ['CONTROL_SPLIT_DEVICE']
    import torch
    names = [torch.cuda.get_device_name(i) for i in range(torch.cuda.device_count())]
    return 'cuda:%d' % next(i for i, x in enumerate(names) if x.endswith('1080 Ti'))


def simulate(job, dt=DT, end=END):
    from embryo import live_cavity as lc
    from embryo import pocket_body as pb
    import torch
    torch.set_num_threads(1)
    dev = device()
    model = pb.BodyCavity(lc.LiveCavityParams.lens(seed=job['seed'], dt=dt, end=end, gradient_device=dev,
                                                   **{**COMMON, **VARIANTS[job['variant']]}))
    try:
        return model.run(), model, None, dev
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:], dev


def summarize(job, result, model, error, dev, end=END, marks=MARKS):
    snapshots = result['snapshots'] if result else model.snapshots
    hit = lambda t: any(abs(t - m) < 1e-9 for m in (*marks, end))
    out = dict(job=job, device=dev, planned_end=end, reached=snapshots[-1]['t'] if snapshots else None,
               cells=[dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner']) for s in snapshots if hit(s['t'])],
               history=[dict(t=s['t'], counts=[s['labels'].count(x) for x in (1, -1, 0)]) for s in snapshots])
    if error:
        out['error'] = error
        return out
    last, events = snapshots[-1], result['lens_events']
    out.update(end=dict(t=last['t'], water=last['water'], counts=last['counts']), opens=sum(e['event'] == 'open' for e in events),
               first=events[0] if events else None, envelope_vol_error=result['envelope_vol_error'])
    return out


def task(job):
    begin = time.monotonic()
    out = summarize(job, *simulate(job))
    out['wall'] = time.monotonic() - begin
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), round(out['wall']), out.get('error', '')[:200]


# ----------------------------------------------------------------------------- measurements
def final(run, end=END):
    snap = next((c for c in run['cells'] if abs(c['t'] - end) < 1e-9), None)
    return snap if snap is not None and 'error' not in run else None


def measures(run):
    """NANOG-high count and fractions of the last snapshot, and how the two fates divide the four 4-cell founders."""
    snap = final(run)
    labels, n = snap['labels'], len(snap['labels'])
    inner = [x for x, i in zip(labels, snap['inner']) if i]
    clones = {}
    for a, x in zip(snap['addresses'], labels):
        clones.setdefault(a[:2], set()).add(x)
    settle = next((h['t'] for h in run['history'] if all(g['counts'][2] == 0 for g in run['history'] if g['t'] >= h['t'])), None)
    return dict(high=labels.count(1), cells=n, fraction=labels.count(1) / n, undecided=labels.count(0),
                inner_cells=len(inner), inner_fraction=inner.count(1) / len(inner) if inner else None,
                pure_founders=sum(len(v) == 1 for v in clones.values()), founders=len(clones), settled=settle)


def reference_labels(seed):
    run = json.loads((REFERENCE / f'w15-control-{seed}.json').read_text())
    snap = next(c for c in run['cells'] if abs(c['t'] - END) < 1e-9)
    return dict(zip(snap['addresses'], snap['labels']))


def score(table, reference=None):
    reference = reference_labels if reference is None else reference
    out, stats = dict.fromkeys(FORECASTS), {}
    mean = lambda v: sum(v) / len(v)
    done = {v: all((v, k) in table and final(table[v, k]) is not None for k in SEEDS) for v in VARIANTS}
    complete = sum((v, k) in table and final(table[v, k]) is not None for v in VARIANTS for k in SEEDS)
    stats.update(complete=complete, total=len(jobs()), done=done,
                 incomplete=[[v, k] for v in VARIANTS for k in SEEDS if (v, k) not in table or final(table[v, k]) is None])
    out['C1'] = complete == len(jobs())
    rows, f = {}, {}
    for v in VARIANTS:
        if not done[v]:
            continue
        rows[v] = [measures(table[v, k]) for k in SEEDS]
        f[v] = mean([r['fraction'] for r in rows[v]])
    stats.update(by_history=rows, fraction=f, inner_fraction={v: mean([r['inner_fraction'] for r in rows[v]]) for v in rows})
    if done['base']:
        same = []
        for k in SEEDS:
            snap = final(table['base', k])
            same.append(dict(zip(snap['addresses'], snap['labels'])) == reference(k))
        stats['base_matches_cpu'] = same
        out['C2'] = all(same)
    gains = sorted(GAINS, key=GAINS.get)
    if all(done[v] for v in gains):
        out['C3'] = all(f[b] <= f[a] + .01 for a, b in zip(gains, gains[1:]))
        ok = [v for v in gains if v != 'base' and .38 <= f[v] <= .48 and all(.30 <= r['fraction'] <= .55 for r in rows[v])]
        stats['gains_in_observed_range'] = ok
        out['C6'] = bool(ok)
        wide = [r for v in gains if GAINS[v] >= .85 for r in rows[v]]
        stats['multiple_of_8_share'] = mean([r['high'] % 8 == 0 for r in wide])
        out['C9'] = stats['multiple_of_8_share'] >= .8
    if done['base'] and done['x3'] and done['cue0']:
        out['C4'] = abs(f['x3'] - f['base']) <= .05 and abs(f['cue0'] - f['base']) <= .05
    if done['g115']:
        out['C5'] = .33 <= f['g115'] <= .45
    if done['g070']:
        out['C7'] = sum(r['fraction'] >= .95 for r in rows['g070']) >= 4
    if out['C1']:
        out['C8'] = all(r['undecided'] == 0 for v in rows for r in rows[v])
    if done['g150'] and done['g115']:
        out['C10'] = f['g150'] <= f['g115'] - .05
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(base.__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py',
             ROOT / 'embryo/pocket_body.py', ROOT / 'embryo/power_cell_batch.py', ROOT / 'embryo/extracellular_amount.py',
             ROOT / 'embryo/regulation.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             ROOT / 'benchmarks/blastocyst_moving_lumen_icm.py', PROTOCOL, VERIFIER, ROOT / 'tests/test_control_split_study.py',
             ROOT / 'tests/test_power_cell_batch.py', *[REFERENCE / f'w15-control-{k}.json' for k in SEEDS]]
    return {str(p): base.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py', 'embryo/power_cell_batch.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, variants=VARIANTS, common=COMMON,
        jobs=len(jobs()), pins=pins()), indent=1))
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
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score()['outcomes'], indent=1))


def check_one(variant):
    job = dict(variant=variant, seed=1316)
    return variant, json.loads(json.dumps(summarize(job, *simulate(job, dt=.5, end=12.), end=12., marks=(10., 12.))))


def cmd_check():
    """Plumbing outside the registered grid: history 1316 at step 0.5 to t = 12 for one variant of each kind, on the
    GPU, through summary and scoring (relabelled as complete runs).  No model outcome printed."""
    begin = time.monotonic()
    os.nice(19)
    kinds = ('base', 'g115', 'x3', 'cue0')
    with ProcessPoolExecutor(len(kinds)) as pool:
        made = dict(pool.map(check_one, kinds))
    for kind, out in made.items():
        print(kind, 'finished on', out['device'] if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
    assert all('error' not in v for v in made.values())
    stand = lambda v: made[v if v in made else 'g115']
    table = {}
    for j in jobs():
        run = json.loads(json.dumps(stand(j['variant'])))
        run['cells'][-1]['t'] = END
        table[key(j)] = run
    result = score(table, reference=lambda k: {})
    assert all(v is not None for v in result['outcomes'].values()), 'a forecast could not be scored'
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
