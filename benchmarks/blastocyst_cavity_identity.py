"""Cavity-to-identity study: what does a growing cavity do to cell fates, and by which route?

Protocol: docs/blastocyst_cavity_identity_protocol.md.  Live model in lens mode with pocket bodies, shell envelope
law, wall tension 0.34 mN/m, zygote to t = 30, histories 1311-1315.  The arms share one history up to the first
opening and differ only in the cavity:

       cavity      the cavity as modelled (about 100 pL)                         steps 0.0625 and 0.125
       none        pump off: no cavity                                           steps 0.0625 and 0.125
       small       archived envelope: the cavity stalls at about 3 pL            step 0.0625
       nocapacity  the cavity moves cells but holds no ligand                    step 0.0625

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
STUDY = 'blastocyst-cavity-identity-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_cavity_identity_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
FINE, COARSE = .0625, .125
END, KEEP_FROM, DOMINANT = 30., 17.5, .8
WATER_PL = 2.68
ARMS = dict(cavity={}, none=dict(pump_stall_pa=0.), small=dict(envelope_law='spring'), nocapacity=dict(cavity_ligand_capacity=0.))
FORECASTS = dict(I1=.80, I2=.70, I3=.50, I4=.55, I5=.80, I6=.65, I7=.50, I8=.50, I9=.70, I10=.55)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    out = [dict(arm=a, seed=s, dt=FINE) for a in ARMS for s in SEEDS]
    return out + [dict(arm=a, seed=s, dt=COARSE) for a in ('cavity', 'none') for s in SEEDS]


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
    """Gate: finished, solver clean, independent ledger closed, envelope consistent, no body on the surface;
    no water at all in the `none` arm and one dominant body in every other arm."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    clean = (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * moved + 1e-9
             and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    if r['job']['arm'] == 'none':
        return clean and r['end']['water'] == 0. and r['first'] is None
    lead = r['end']['lead']
    return clean and len(lead) == 1 and str(lead[0]).startswith('B') and r['end']['share'] >= DOMINANT


def labels_at(r, index=-1):
    snap = r['cells'][index]
    return dict(zip(snap['addresses'], snap['labels']))


def changed(a, b, index=-1):
    """Cells (by address) whose label differs between two runs at one snapshot."""
    x, y = labels_at(a, index), labels_at(b, index)
    if set(x) != set(y):
        raise ValueError('runs do not hold the same cells')
    return sorted(k for k in x if x[k] != y[k])


def n_count(r):
    return sum(v == 1 for v in labels_at(r).values())


def mean_ligand(r):
    state = r['cells'][-1]['state']
    return sum(row[2] for row in state) / len(state)


def sign(x):
    return (x > 0) - (x < 0)


def first_difference(cav, non):
    """Time of the first snapshot at which any cell's label differs, and the cavity's water (pL) then."""
    for i, (a, b) in enumerate(zip(cav['cells'], non['cells'])):
        if a['t'] != b['t']:
            raise ValueError('snapshot times differ')
        if changed(cav, non, i):
            return a['t'], a['water'] * WATER_PL
    return None


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s, d=FINE: table.get((arm, s, d))
    stats['valid'], stats['total'] = sum(valid(v) for v in table.values()), len(jobs())
    stats['invalid'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not valid(v))
    out['I1'] = len(table) == len(jobs()) and stats['valid'] == len(jobs())
    ok = lambda *arms, d=FINE: all(valid(get(a, s, d)) for a in arms for s in SEEDS)
    if ok('cavity', 'none'):
        cav, non = {s: get('cavity', s) for s in SEEDS}, {s: get('none', s) for s in SEEDS}
        diff = {s: changed(cav[s], non[s]) for s in SEEDS}
        stats['changed_cavity'] = {s: len(v) for s, v in diff.items()}
        out['I2'] = all(len(v) >= 3 for v in diff.values())
        stats['counts_none'] = {s: non[s]['end']['counts'] for s in SEEDS}
        stats['counts_cavity'] = {s: cav[s]['end']['counts'] for s in SEEDS}
        gain = {s: n_count(cav[s]) - n_count(non[s]) for s in SEEDS}
        stats['n_gain'] = gain
        out['I4'] = all(v >= 0 for v in gain.values())
        ratio = {s: mean_ligand(cav[s]) / mean_ligand(non[s]) for s in SEEDS}
        stats['ligand_ratio'] = ratio
        out['I5'] = all(v <= .7 for v in ratio.values())
        # I8: cells committed without a cavity (same nonzero label at the cavity run's opening and at the end)
        held = moved = 0
        # I9: are changed cells enriched among the cells facing the cavity at the end?
        facing_changed = facing = away_changed = away = 0
        transitions = {}
        for s in SEEDS:
            opening = cav[s]['first']['t']
            start = next(i for i, c in enumerate(non[s]['cells']) if c['t'] >= opening)
            before, after, with_cavity = labels_at(non[s], start), labels_at(non[s]), labels_at(cav[s])
            for cell, label in after.items():
                if label != 0 and before[cell] == label:
                    held += 1
                    moved += with_cavity[cell] != label
                pair = f'{label}>{with_cavity[cell]}'
                transitions[pair] = transitions.get(pair, 0) + 1
            body = max(cav[s]['trace'][-1]['bodies'], key=lambda b: b['water'])
            touch = set(body['cells'])
            for cell in after:
                if cell in touch:
                    facing += 1; facing_changed += cell in diff[s]
                else:
                    away += 1; away_changed += cell in diff[s]
        stats['committed'], stats['committed_changed'] = held, moved
        stats['transitions_none_to_cavity'] = transitions
        out['I8'] = held > 0 and moved / held < .10
        stats['facing'], stats['facing_changed'], stats['away'], stats['away_changed'] = facing, facing_changed, away, away_changed
        out['I9'] = facing > 0 and away > 0 and facing_changed / facing > away_changed / away
        first = {s: first_difference(cav[s], non[s]) for s in SEEDS}
        stats['first_difference'] = first
        out['I10'] = all(v is None or v[1] > 10. for v in first.values())
        if ok('small'):
            small = {s: len(changed(get('small', s), non[s])) for s in SEEDS}
            stats['changed_small'] = small
            stats['small_water_pl'] = {s: get('small', s)['end']['water'] * WATER_PL for s in SEEDS}
            out['I3'] = all(v <= 2 for v in small.values())
        if ok('nocapacity'):
            bare = {s: len(changed(get('nocapacity', s), non[s])) for s in SEEDS}
            stats['changed_nocapacity'] = bare
            out['I6'] = sum(bare[s] < len(diff[s]) for s in SEEDS) >= 4
        if ok('cavity', 'none', d=COARSE):
            coarse = {s: n_count(get('cavity', s, COARSE)) - n_count(get('none', s, COARSE)) for s in SEEDS}
            stats['n_gain_coarse'] = coarse
            stats['changed_cavity_coarse'] = {s: len(changed(get('cavity', s, COARSE), get('none', s, COARSE))) for s in SEEDS}
            out['I7'] = all(sign(coarse[s]) == sign(gain[s]) for s in SEEDS)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_cavity_identity.py', ROOT / 'reviews/2026-12-07-claude-cavity-identity-verify.py']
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
    """Full runs outside the registered grid (history 1316, step 0.5, to t = 23) in three arms, through summary
    and scoring; no outcome printed."""
    begin = time.monotonic()
    made = {}
    for arm in ('none', 'nocapacity', 'small'):
        job = dict(arm=arm, seed=1316, dt=.5)
        out = summarize(simulate(job, end=23.))
        json.loads(json.dumps(out))
        assert out['end']['t'] == 23. and out['cells'][0]['t'] >= KEEP_FROM and len(out['cells'][-1]['labels']) == 64
        out['end']['t'] = END
        made[arm] = out
    assert made['none']['end']['water'] == 0. and made['none']['first'] is None
    for arm in ('nocapacity', 'small'):                      # arms share one history until the pump starts
        for x, y in zip(made['none']['cells'], made[arm]['cells']):
            assert x['t'] == y['t'] and (x['t'] > 18. or x['state'] == y['state'])
    made['cavity'] = made['nocapacity']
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
