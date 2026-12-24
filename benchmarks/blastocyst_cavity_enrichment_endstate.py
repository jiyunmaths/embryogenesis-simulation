"""Cavity enrichment and end state: can secretion into the cavity enrich it, and where does the embryo settle by t = 48?

Protocol: docs/blastocyst_cavity_enrichment_endstate_protocol.md.  Live model in lens mode with pocket bodies, shell
envelope law, wall tension 0.34 mN/m, cavity ligand compartment (no decay), zygote to t = 48, step 0.125,
histories 1311-1315.  Arms share one history up to the first opening:

       none           pump off: no cavity
       plain          the new default: cells secrete only to their own site
       iso            secretion spread evenly over the cell surface (cavity_secretion = 1)
       iso_slow       the same, with cell-cavity ligand exchange cut tenfold
       directed_slow  secretion directed at the cavity (cavity_secretion = 5), exchange cut tenfold

Commands: check, register, run, score.
"""
import argparse
import hashlib
import json
import os
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-cavity-enrichment-endstate-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_cavity_enrichment_endstate_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
DT, MID, END, KEEP_FROM, DOMINANT = .125, 30., 48., 17.5, .8
WATER_PL = 2.68
ARMS = dict(none=dict(pump_stall_pa=0.), plain={}, iso=dict(cavity_secretion=1.),
            iso_slow=dict(cavity_secretion=1., cavity_exchange=.1),
            directed_slow=dict(cavity_secretion=5., cavity_exchange=.1))
FORECASTS = dict(N1=.70, N2=.85, N3=.60, N4=.60, N5=.65, N6=.45, N7=.80, N8=.55, N9=.75, N10=.60, N11=.65, N12=.60)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    return [dict(arm=a, seed=s) for a in ARMS for s in SEEDS]


def key(job):
    return job['arm'], job['seed']


def name(job):
    return f"{job['arm']}-{job['seed']}"


def settings(job):
    return {**dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34,
                   cavity_ligand='compartment', cavity_ligand_decay=0.), **ARMS[job['arm']]}


def simulate(job, end=END, dt=DT):
    """Returns (result or None, model, error text)."""
    from embryo import live_cavity as lc
    from embryo import pocket_body as pb
    model = pb.BodyCavity(lc.LiveCavityParams.lens(seed=job['seed'], dt=dt, end=end, **settings(job)))
    try:
        return model.run(), model, None
    except Exception as error:                               # the partial history is kept
        return None, model, repr(error) + '\n' + traceback.format_exc()[-2000:]


def summarize(result, model, error):
    snapshots = result['snapshots'] if result else model.snapshots
    cells = [dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'], water=s['water'])
             for s in snapshots if s['t'] >= KEEP_FROM]
    trace = [dict(t=r['t'], bodies=[dict(id=b['id'], water=b['water'], cells=b['cells'], near_um=b['near_um'], far_um=b['far_um'],
                                         pressure_pa=b['pressure_pa']) for b in r['bodies']])
             for r in model.body_trace if r['bodies']]
    out = dict(reached=snapshots[-1]['t'] if snapshots else None, cells=cells, trace=trace, ligand=model.ligand_trace,
               body_log=model.body_log)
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
    out = summarize(*simulate(job))
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), out['wall'], out.get('error', '')[:200]


# ----------------------------------------------------------------------------- scoring
def complete(r):
    """Finished at t = 48 with a clean solver, closed water ledger, consistent envelope and no body on the surface;
    no water in `none`, one dominant body elsewhere."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    clean = (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
             and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    if r['job']['arm'] == 'none':
        return clean and r['end']['water'] == 0. and r['first'] is None
    lead = r['end']['lead']
    return clean and len(lead) == 1 and str(lead[0]).startswith('B') and r['end']['share'] >= DOMINANT


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def reached(r, t=MID):
    """The run got to time t (it may have failed later) and, unless it is `none`, holds a body with tracked ligand then."""
    if r is None or r.get('reached') is None or r['reached'] < t - 1e-9 or at(r['cells'], t) is None:
        return False
    return r['job']['arm'] == 'none' or (at(r['trace'], t) is not None and at(r['ligand'], t) is not None)


def labels(r, t):
    snap = at(r['cells'], t)
    return dict(zip(snap['addresses'], snap['labels']))


def ligand(r, t):
    snap = at(r['cells'], t)
    return {a: row[2] for a, row in zip(snap['addresses'], snap['state'])}


def changed(a, b, t):
    x, y = labels(a, t), labels(b, t)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def lead(r, t):
    return max(at(r['trace'], t)['bodies'], key=lambda b: b['water'])


def enrichment(r, t):
    """Cavity ligand concentration over the mean of the cells facing it."""
    body = lead(r, t)
    cavity = next(b['concentration'] for b in at(r['ligand'], t)['bodies'] if b['id'] == body['id'])
    near = [v for a, v in ligand(r, t).items() if a in set(body['cells'])]
    return cavity / (sum(near) / len(near))


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s: table.get((arm, s))
    stats['complete'] = sum(complete(v) for v in table.values())
    stats['incomplete'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not complete(v))
    stats['reached'] = {'-'.join(map(str, k)): v.get('reached') for k, v in table.items()}
    stats['total'] = len(jobs())
    out['N6'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    mid = lambda *arms: all(reached(get(a, s)) for a in arms for s in SEEDS)
    done = lambda *arms: all(complete(get(a, s)) for a in arms for s in SEEDS)
    rich = {a: {s: enrichment(get(a, s), MID) for s in SEEDS} for a in ('plain', 'iso', 'iso_slow', 'directed_slow') if mid(a)}
    stats['enrichment_30'] = rich
    if 'iso' in rich:
        out['N1'] = all(.98 <= v <= 1.10 for v in rich['iso'].values())
        if 'iso_slow' in rich:
            out['N2'] = all(rich['iso_slow'][s] > rich['iso'][s] for s in SEEDS)
    if 'directed_slow' in rich:
        out['N3'] = all(v >= 1.3 for v in rich['directed_slow'].values())
    for arm in ('plain', 'iso', 'iso_slow', 'directed_slow'):
        if mid(arm, 'none'):
            stats[f'changed_30_{arm}'] = {s: len(changed(get(arm, s), get('none', s), MID)) for s in SEEDS}
    if mid('directed_slow', 'none'):
        out['N4'] = all(v <= 2 for v in stats['changed_30_directed_slow'].values())
        lift = {}
        for s in SEEDS:
            r, n = get('directed_slow', s), get('none', s)
            face = set(lead(r, MID)['cells'])
            cells = [c for c, v in labels(n, MID).items() if v == -1 and c in face]
            a, b = ligand(n, MID), ligand(r, MID)
            lift[s] = sum(b[c] for c in cells) / sum(a[c] for c in cells) if cells else None
        stats['directed_ligand_lift_facing_gata6'] = lift
        out['N5'] = all(v is not None and v > 1. for v in lift.values())
    if done('none'):
        counts = lambda r, t: [list(labels(r, t).values()).count(k) for k in (1, -1, 0)]
        stats['none_counts_30_48'] = {s: [counts(get('none', s), MID), counts(get('none', s), END)] for s in SEEDS}
        out['N7'] = all(a == b for a, b in stats['none_counts_30_48'].values())
    if done('plain'):
        water = {s: [at(get('plain', s)['cells'], t)['water'] * WATER_PL for t in (MID, 46., END)] for s in SEEDS}
        stats['plain_water_pl_30_46_48'] = water
        out['N8'] = all(200. <= w[2] <= 450. for w in water.values())
        out['N9'] = all(w[2] / w[1] > 1.02 for w in water.values())
        place = {s: [lead(get('plain', s), END)[k] for k in ('near_um', 'far_um')] for s in SEEDS}
        stats['plain_near_far_48'] = place
        stats['plain_pressure_48'] = {s: lead(get('plain', s), END)['pressure_pa'] for s in SEEDS}
        out['N11'] = sum(far >= 3. * near for near, far in place.values()) >= 4
    for arm in ('plain', 'iso', 'iso_slow', 'directed_slow'):
        if done(arm, 'none'):
            stats[f'changed_48_{arm}'] = {s: len(changed(get(arm, s), get('none', s), END)) for s in SEEDS}
            stats[f'counts_48_{arm}'] = {s: get(arm, s)['end']['counts'] for s in SEEDS}
            stats[f'enrichment_48_{arm}'] = {s: enrichment(get(arm, s), END) for s in SEEDS}
    if 'changed_48_plain' in stats:
        out['N10'] = all(v <= 2 for v in stats['changed_48_plain'].values())
    if done('directed_slow', 'none'):
        out['N12'] = all(get('directed_slow', s)['end']['counts'][1] >= get('none', s)['end']['counts'][1] for s in SEEDS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_cavity_enrichment_endstate.py', ROOT / 'tests/test_cavity_ligand.py',
             ROOT / 'reviews/2026-12-07-claude-cavity-enrichment-endstate-verify.py']
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    for p in ('embryo/live_cavity.py', 'embryo/lens_hydraulics.py', 'embryo/pocket_body.py'):
        (OUT / ('pinned_' + Path(p).name)).write_bytes((ROOT / p).read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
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
    print(json.dumps(cmd_score(), indent=1))


def cmd_check():
    """Feasibility and plumbing outside the registered grid: history 1316 at step 0.5 to t = 48 in arms none and
    directed_slow, through summary and scoring.  Reports only whether each run finished; no outcome printed."""
    begin = time.monotonic()
    made = {}
    for arm in ('none', 'directed_slow'):
        job = dict(arm=arm, seed=1316)
        out = summarize(*simulate(job, dt=.5))
        out['job'] = job
        json.loads(json.dumps(out))
        print(arm, 'finished' if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
        made[arm] = out
    for x, y in zip(made['none']['cells'], made['directed_slow']['cells']):   # one history until the pump starts
        assert x['t'] == y['t'] and (x['t'] > 18. or x['state'] == y['state'])
    for arm in ('plain', 'iso', 'iso_slow'):
        made[arm] = made['directed_slow']
    score({key(j): dict(made[j['arm']], job=j) for j in jobs()})
    print(f'check completed in {time.monotonic() - begin:.1f} s (no outcome printed)')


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
