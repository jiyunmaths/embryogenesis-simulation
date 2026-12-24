"""Cavity ligand compartment study: with the cavity as its own ligand site, what does it do to cell fates?

Protocol: docs/blastocyst_cavity_ligand_compartment_protocol.md.  Live model in lens mode with pocket bodies, shell
envelope law, wall tension 0.34 mN/m, zygote to t = 30, histories 1311-1315.  Arms share one history up to the
first opening:

       none      pump off: no cavity                                                    step 0.125
       capacity  archived rule: cavity water is extra capacity of the facing cells       step 0.125
       stable    cavity is a ligand compartment with no decay                            steps 0.125 and 0.0625
       partial   compartment, ligand decays at a tenth of the tissue rate                step 0.125
       decaying  compartment, ligand decays at the tissue rate                           step 0.125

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
STUDY = 'blastocyst-cavity-ligand-compartment-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_cavity_ligand_compartment_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
FINE, COARSE = .0625, .125
END, KEEP_FROM, DOMINANT = 30., 17.5, .8
WATER_PL = 2.68
ARMS = dict(none=dict(pump_stall_pa=0.), capacity={}, stable=dict(cavity_ligand='compartment'),
            partial=dict(cavity_ligand='compartment', cavity_ligand_decay=.1),
            decaying=dict(cavity_ligand='compartment', cavity_ligand_decay=1.))
EARLIER = {1311: 16, 1312: 24, 1313: 10, 1314: 10, 1315: 9}      # cells changed by `capacity` at step 0.125 in cavity-identity-v1
FORECASTS = dict(C1=.70, C2=.90, C3=.55, C4=.60, C5=.70, C6=.55, C7=.65, C8=.65, C9=.55, C10=.70)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    out = [dict(arm=a, seed=s, dt=COARSE) for a in ARMS for s in SEEDS]
    return out + [dict(arm='stable', seed=s, dt=FINE) for s in SEEDS]


def key(job):
    return job['arm'], job['seed'], job['dt']


def name(job):
    return f"{job['arm']}-{job['seed']}-dt{job['dt']:g}"


def settings(job):
    return {**dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', wall_tension_mN_m=.34), **ARMS[job['arm']]}


def simulate(job, end=END):
    from embryo import live_cavity as lc
    return lc.run(lc.LiveCavityParams.lens(seed=job['seed'], dt=job['dt'], end=end, **settings(job)))


def summarize(result):
    last = result['snapshots'][-1]
    events = result['lens_events']
    cells = [dict(t=s['t'], addresses=s['addresses'], labels=s['labels'], inner=s['inner'], state=s['state'], water=s['water'])
             for s in result['snapshots'] if s['t'] >= KEEP_FROM]
    trace = [dict(t=r['t'], bodies=[dict(id=b['id'], water=b['water'], cells=b['cells'], near_um=b['near_um'], far_um=b['far_um'])
                                    for b in r['bodies']])
             for r in result.get('body_trace', []) if r['bodies']]
    return dict(end=dict(t=last['t'], water=last['water'], wet=last['wet'], share=last['share'], lead=last['lead'],
                         counts=last['counts']),
                first=events[0] if events else None, opens=sum(e['event'] == 'open' for e in events),
                body_log=result.get('body_log', []), cells=cells, trace=trace,
                cavity_ligand=(result.get('ligand_trace') or [None])[-1],
                ledger=result['lens_ledger_pl'], status=result['lens_status'],
                envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.))


def task(job):
    begin = time.monotonic()
    try:
        out = summarize(simulate(job))
    except Exception as error:                               # preserved as a failed run
        out = dict(error=repr(error), traceback=traceback.format_exc()[-2000:])
    out.update(job=job, wall=time.monotonic() - begin)
    (OUT / 'runs').mkdir(parents=True, exist_ok=True)
    (OUT / 'runs' / f'{name(job)}.json').write_text(json.dumps(out))
    return name(job), out['wall'], out.get('error', '')


# ----------------------------------------------------------------------------- scoring
def valid(r):
    """Gate: finished (which includes the model's own ligand conservation check), solver clean, independent water
    ledger closed, envelope consistent, no body on the surface; no water in `none`, one dominant body elsewhere;
    a compartment arm must report its cavity's ligand at the end."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    clean = (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
             and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    arm = r['job']['arm']
    if arm == 'none':
        return clean and r['end']['water'] == 0. and r['first'] is None
    lead = r['end']['lead']
    clean = clean and len(lead) == 1 and str(lead[0]).startswith('B') and r['end']['share'] >= DOMINANT
    if arm == 'capacity':
        return clean and r['cavity_ligand'] is None
    return clean and r['cavity_ligand'] is not None and r['cavity_ligand']['t'] == END and len(r['cavity_ligand']['bodies']) == 1


def labels_at(r, index=-1):
    snap = r['cells'][index]
    return dict(zip(snap['addresses'], snap['labels']))


def changed(a, b):
    x, y = labels_at(a), labels_at(b)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def ligand(r):
    snap = r['cells'][-1]
    return {a: row[2] for a, row in zip(snap['addresses'], snap['state'])}


def mean_ligand(r):
    v = ligand(r)
    return sum(v.values()) / len(v)


def facing(r):
    return set(max(r['trace'][-1]['bodies'], key=lambda b: b['water'])['cells'])


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s, d=COARSE: table.get((arm, s, d))
    stats['valid'], stats['total'] = sum(valid(v) for v in table.values()), len(jobs())
    stats['invalid'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not valid(v))
    out['C1'] = len(table) == len(jobs()) and stats['valid'] == len(jobs())
    ok = lambda *arms, d=COARSE: all(valid(get(a, s, d)) for a in arms for s in SEEDS)
    n = {}
    for arm in ('capacity', 'stable', 'partial', 'decaying'):
        if ok(arm, 'none'):
            n[arm] = {s: len(changed(get(arm, s), get('none', s))) for s in SEEDS}
            stats[f'changed_{arm}'] = n[arm]
            stats[f'counts_{arm}'] = {s: get(arm, s)['end']['counts'] for s in SEEDS}
            stats[f'ligand_ratio_{arm}'] = {s: mean_ligand(get(arm, s)) / mean_ligand(get('none', s)) for s in SEEDS}
    if ok('none'):
        stats['counts_none'] = {s: get('none', s)['end']['counts'] for s in SEEDS}
    if 'capacity' in n:
        out['C2'] = n['capacity'] == EARLIER
    if 'stable' in n:
        out['C3'] = all(v <= 2 for v in n['stable'].values())
        out['C8'] = all(v >= .9 for v in stats['ligand_ratio_stable'].values())
        inside = {}
        for s in SEEDS:
            r = get('stable', s)
            near = [v for a, v in ligand(r).items() if a in facing(r)]
            c = r['cavity_ligand']['bodies'][0]['concentration']
            inside[s] = [min(near), c, max(near)]
        stats['stable_cavity_between_facing'] = inside
        out['C9'] = all(lo <= c <= hi for lo, c, hi in inside.values())
    if 'decaying' in n:
        out['C4'] = sum(v >= 3 for v in n['decaying'].values()) >= 4
        moved = [(labels_at(get('none', s))[c], labels_at(get('decaying', s))[c]) for s in SEEDS
                 for c in changed(get('decaying', s), get('none', s))]
        stats['decaying_transitions'] = {f'{a}>{b}': moved.count((a, b)) for a, b in sorted(set(moved))}
        out['C7'] = len(moved) > 0 and all(a == -1 for a, _ in moved)
        if 'capacity' in n:
            out['C5'] = all(n['decaying'][s] < n['capacity'][s] for s in SEEDS)
        if 'stable' in n and 'partial' in n:
            out['C6'] = all(n['stable'][s] <= n['partial'][s] <= n['decaying'][s] for s in SEEDS)
    if 'stable' in n and ok('stable', d=FINE):
        # the no-cavity run is taken at step 0.125 for both: class counts without a cavity were identical at the
        # two steps in cavity-identity-v1 except one cell in 1315, so the comparison is of the changed-cell SETS
        fine = {s: len(changed(get('stable', s, FINE), get('none', s))) for s in SEEDS}
        stats['changed_stable_fine'] = fine
        out['C10'] = all(abs(fine[s] - n['stable'][s]) <= 1 for s in SEEDS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_cavity_ligand_compartment.py', ROOT / 'tests/test_cavity_ligand.py', ROOT / 'reviews/2026-12-07-claude-cavity-ligand-compartment-verify.py']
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
        for future in as_completed([pool.submit(task, j) for j in sorted(jobs(), key=lambda j: j['dt'])]):
            print('finished', *future.result(), flush=True)
    print(json.dumps(cmd_score(), indent=1))


def cmd_check():
    """Full runs outside the registered grid (history 1316, step 0.5, to t = 23) in arms none, stable and decaying,
    through summary and scoring; no outcome printed."""
    begin = time.monotonic()
    made = {}
    for arm in ('none', 'stable', 'decaying'):
        job = dict(arm=arm, seed=1316, dt=.5)
        out = summarize(simulate(job, end=23.))
        json.loads(json.dumps(out))
        assert out['end']['t'] == 23. and out['cells'][0]['t'] >= KEEP_FROM and len(out['cells'][-1]['labels']) == 64
        if arm != 'none':                                    # a body exists and its ligand was tracked to the end
            assert out['trace'] and out['cavity_ligand']['t'] == 23. and out['cavity_ligand']['bodies'][0]['ligand'] > 0.
            out['cavity_ligand']['t'] = END
        out['end']['t'] = END
        made[arm] = out
    assert made['none']['end']['water'] == 0. and made['none']['first'] is None
    for arm in ('stable', 'decaying'):                       # arms share one history until the pump starts
        for x, y in zip(made['none']['cells'], made[arm]['cells']):
            assert x['t'] == y['t'] and (x['t'] > 18. or x['state'] == y['state'])
    made['partial'] = made['stable']
    made['capacity'] = dict(made['stable'], cavity_ligand=None)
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
