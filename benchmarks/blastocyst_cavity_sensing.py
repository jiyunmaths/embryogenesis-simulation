"""Cavity sensing study: if the cells facing the cavity read its ligand directly, does the cavity shape fates?

Protocol: docs/blastocyst_cavity_sensing_protocol.md.  Live model in lens mode with pocket bodies, shell envelope
law, wall tension 0.34 mN/m, cavity ligand compartment (no decay), zygote to t = 42, step 0.125, histories
1311-1315.  Arms share one history up to the first opening:

       none              pump off: no cavity
       plain             the default: cells secrete to, read and take up from their own site only
       even              secretion and receptors spread evenly over the cell surface
       face_only         receptors gathered on the cavity face; secretion not directed; normal exchange
       apical            secretion and receptors both directed at the cavity, exchange cut tenfold
       apical_no_uptake  the same, but cells take nothing from the cavity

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
STUDY = 'blastocyst-cavity-sensing-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_cavity_sensing_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
DT, MID, END, KEEP_FROM, DOMINANT = .125, 30., 42., 17.5, .8
WATER_PL = 2.68
DIRECTED = dict(cavity_secretion=5., cavity_exchange=.1, cavity_sensing=5.)
ARMS = dict(none=dict(pump_stall_pa=0.), plain={}, even=dict(cavity_secretion=1., cavity_sensing=1.),
            face_only=dict(cavity_sensing=5.), apical=DIRECTED, apical_no_uptake=dict(DIRECTED, cavity_uptake=False))
CAVITY_ARMS = tuple(a for a in ARMS if a != 'none')
FORECASTS = dict(D1=.75, D2=.90, D3=.75, D4=.65, D5=.65, D6=.55, D7=.50, D8=.85, D9=.50, D10=.45)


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
    out = dict(reached=snapshots[-1]['t'] if snapshots else None, cells=cells, trace=trace,
               ligand=[x for x in model.ligand_trace if abs(x['t'] % 1.) < 1e-9],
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
    """Finished at t = 42 with a clean solver, closed water ledger, consistent envelope and no body on the surface;
    no water in `none`, one dominant body elsewhere."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    clean = (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
             and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    if r['job']['arm'] == 'none':
        return clean and r['end']['water'] == 0. and r['first'] is None
    lead = r['end']['lead']
    return (clean and len(lead) == 1 and str(lead[0]).startswith('B') and r['end']['share'] >= DOMINANT
            and at(r['trace'], END) is not None and at(r['ligand'], END) is not None)


def at(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def labels(r, t=END):
    snap = at(r['cells'], t)
    return dict(zip(snap['addresses'], snap['labels']))


def changed(a, b, t=END):
    x, y = labels(a, t), labels(b, t)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def lead(r, t=END):
    return max(at(r['trace'], t)['bodies'], key=lambda b: b['water'])


def enrichment(r, t=END):
    """Cavity ligand concentration over the mean own-site concentration of the cells facing it."""
    body = lead(r, t)
    cavity = next(b['concentration'] for b in at(r['ligand'], t)['bodies'] if b['id'] == body['id'])
    snap = at(r['cells'], t)
    near = [row[2] for a, row in zip(snap['addresses'], snap['state']) if a in set(body['cells'])]
    return cavity / (sum(near) / len(near))


def lining(r, t=END):
    """Fraction of GATA6-high cells among cells facing the cavity, and among the rest."""
    face, lab = set(lead(r, t)['cells']), labels(r, t)
    inside = [v == -1 for c, v in lab.items() if c in face]
    outside = [v == -1 for c, v in lab.items() if c not in face]
    return sum(inside) / len(inside), (sum(outside) / len(outside) if outside else None)


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s: table.get((arm, s))
    stats['complete'] = sum(complete(v) for v in table.values())
    stats['incomplete'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not complete(v))
    stats['reached'] = {'-'.join(map(str, k)): v.get('reached') for k, v in table.items()}
    stats['total'] = len(jobs())
    out['D1'] = len(table) == len(jobs()) and stats['complete'] == len(jobs())
    done = lambda *arms: all(complete(get(a, s)) for a in arms for s in SEEDS)
    n = {}
    for arm in CAVITY_ARMS:
        if done(arm):
            stats[f'enrichment_{arm}'] = {s: enrichment(get(arm, s)) for s in SEEDS}
            stats[f'lining_{arm}'] = {s: lining(get(arm, s)) for s in SEEDS}
            stats[f'counts_{arm}'] = {s: get(arm, s)['end']['counts'] for s in SEEDS}
            stats[f'water_pl_{arm}'] = {s: get(arm, s)['end']['water'] * WATER_PL for s in SEEDS}
            if done('none'):
                n[arm] = {s: changed(get(arm, s), get('none', s)) for s in SEEDS}
                stats[f'changed_{arm}'] = {s: len(v) for s, v in n[arm].items()}
    if done('none'):
        stats['counts_none'] = {s: get('none', s)['end']['counts'] for s in SEEDS}
    quiet = lambda arm: all(len(v) <= 2 for v in n[arm].values())
    if 'plain' in n:
        out['D2'] = all(len(v) == 0 for v in n['plain'].values())
    if 'even' in n:
        out['D3'] = quiet('even')
    if 'face_only' in n:
        out['D4'] = quiet('face_only')
    if 'apical' in n:
        out['D9'] = quiet('apical')
    if done('apical_no_uptake'):
        rich = stats['enrichment_apical_no_uptake']
        out['D5'] = all(v >= 1.2 for v in rich.values())
        if done('apical'):
            out['D8'] = all(stats['enrichment_apical'][s] < rich[s] for s in SEEDS)
        out['D10'] = sum(b is not None and a > b for a, b in stats['lining_apical_no_uptake'].values()) >= 4
    if 'apical_no_uptake' in n:
        moved = n['apical_no_uptake']
        out['D6'] = sum(len(v) >= 3 for v in moved.values()) >= 4
        ok, any_change = True, False
        for s in SEEDS:
            face, before = set(lead(get('apical_no_uptake', s))['cells']), labels(get('none', s))
            for c in moved[s]:
                any_change = True
                ok = ok and c in face and before[c] == 1
        out['D7'] = any_change and ok
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_cavity_sensing.py', ROOT / 'tests/test_cavity_ligand.py',
             ROOT / 'reviews/2026-12-07-claude-cavity-sensing-verify.py']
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
    """Plumbing outside the registered grid: history 1316 at step 0.5 to t = 42 in arms none, apical and
    apical_no_uptake, through summary and scoring.  Reports only whether each run finished; no outcome printed."""
    begin = time.monotonic()
    made = {}
    for arm in ('none', 'apical', 'apical_no_uptake'):
        job = dict(arm=arm, seed=1316)
        out = summarize(*simulate(job, dt=.5))
        out['job'] = job
        json.loads(json.dumps(out))
        print(arm, 'finished' if 'error' not in out else 'FAILED at t = %s: %s' % (out['reached'], out['error'][:300]))
        if arm != 'none' and 'error' not in out:
            assert len(at(out['ligand'], END)['read']) == 64
        made[arm] = out
    for arm in ('apical', 'apical_no_uptake'):               # one history until the pump starts
        for x, y in zip(made['none']['cells'], made[arm]['cells']):
            assert x['t'] == y['t'] and (x['t'] > 18. or x['state'] == y['state'])
    for arm in ('plain', 'even', 'face_only'):
        made[arm] = made['apical']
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
