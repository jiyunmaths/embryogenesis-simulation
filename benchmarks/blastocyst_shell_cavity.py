"""Shell-law cavity study: with a physically scaled envelope, does one cavity grow to blastocyst size and sit to one side?

Protocol: docs/blastocyst_shell_cavity_protocol.md.  Live model in lens mode with pocket bodies and the shell
envelope law, zygote to t = 30, 50 nm gap, 3% seed spread.

Arms:  main       histories 1311-1315, steps 0.25, 0.125, 0.0625, wall tension 0.34 mN/m    (15 runs)
       fresh      histories 1317-1321, step 0.125, wall tension 0.34 mN/m                    (5 runs)
       tension05  histories 1311-1315, step 0.125, wall tension 0.5 mN/m                     (5 runs)
       open       histories 1311-1315, step 0.125, enclosure rule off                        (5 runs)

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
STUDY = 'blastocyst-shell-cavity-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_shell_cavity_protocol.md'
SEEN, FRESH = (1311, 1312, 1313, 1314, 1315), (1317, 1318, 1319, 1320, 1321)
DTS = (.25, .125, .0625)
END, DOMINANT = 30., .8
LEDGER_RELATIVE = 1e-5
NEAR_UM, FAR_UM, OPPOSITE = 8., 20., -.8
WATER_PL = 2.68
ARMS = dict(main=dict(wall_tension_mN_m=.34), fresh=dict(wall_tension_mN_m=.34), tension05=dict(wall_tension_mN_m=.5),
            open=dict(wall_tension_mN_m=.34, body_enclosed=False))
FORECASTS = dict(S1=.80, S2=.65, S3=.60, S4=.75, S5=.55, S6=.60, S7=.80, S8=.75, S9=.55, S10=.65, S11=.70, S12=.50)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    out = [dict(arm='main', seed=s, dt=d) for s in SEEN for d in DTS]
    out += [dict(arm='fresh', seed=s, dt=.125) for s in FRESH]
    out += [dict(arm=a, seed=s, dt=.125) for a in ('tension05', 'open') for s in SEEN]
    return out


def key(job):
    return job['arm'], job['seed'], job['dt']


def name(job):
    return f"{job['arm']}-{job['seed']}-dt{job['dt']:g}"


def settings(job):
    return dict(seed_spread=.03, body_fraction=.8, envelope_law='shell', **ARMS[job['arm']])


def simulate(job, end=END):
    from embryo import live_cavity as lc
    return lc.run(lc.LiveCavityParams.lens(seed=job['seed'], dt=job['dt'], end=end, **settings(job)))


BODY_KEYS = ('id', 'water', 'pressure_pa', 'depth', 'outer_cells', 'inner_cells', 'inner_area_fraction', 'roundness',
             'surface_area', 'radius_um', 'near_um', 'far_um', 'embryo_radius_um', 'inner_total', 'inner_side_cos')


def summarize(result):
    last = result['snapshots'][-1]
    events = result['lens_events']
    trace = [dict(t=r['t'], bodies=[dict({k: b[k] for k in BODY_KEYS}, cells=len(b['cells'])) for b in r['bodies']])
             for r in result.get('body_trace', []) if r['bodies']]
    return dict(end=dict(t=last['t'], water=last['water'], wet=last['wet'], share=last['share'], lead=last['lead'],
                         counts=last['counts']),
                first=events[0] if events else None,
                opens=sum(e['event'] == 'open' for e in events), closes=sum(e['event'] == 'close' for e in events),
                body_log=result.get('body_log', []), bodies_final=result.get('bodies_final', []), trace=trace,
                ledger=result['lens_ledger_pl'], status=result['lens_status'], dropped_pl=result['lens_dropped_pl'],
                envelope_vol_error=result['envelope_vol_error'], surface_area_max=result.get('body_surface_area_max', 0.),
                surface_nudges=result.get('surface_nudges', 0), rejected_steps=result.get('rejected_steps', 0),
                failed_promotions=result.get('failed_promotions', 0))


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
    """Gate: finished, solver clean, independent ledger closed to 1e-5 of the water moved, envelope consistent,
    and (except with the enclosure rule off) no body ever on the surface."""
    if r is None or 'error' in r:
        return False
    moved = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == END and not r['status'] and r['ledger']['residual_abs'] < LEDGER_RELATIVE * max(moved, 1e-300)
            and r['envelope_vol_error'] < 1e-9 and (r['job']['arm'] == 'open' or r['surface_area_max'] == 0.))


def one_body(r):
    lead = r['end']['lead']
    return len(lead) == 1 and str(lead[0]).startswith('B') and r['end']['share'] >= DOMINANT


def lead_body(r):
    last = r['trace'][-1]['bodies'] if r['trace'] and r['trace'][-1]['t'] == END else []
    return max(last, key=lambda b: b['water']) if last else None


def to_one_side(r):
    """Thin tissue over the cavity on one side, thick on the other."""
    b = lead_body(r)
    return b is not None and b['near_um'] <= NEAR_UM and b['far_um'] >= FAR_UM


def same_pair(a, b):
    return a['first'] is not None and b['first'] is not None and sorted(a['first']['pair']) == sorted(b['first']['pair'])


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s, d: table.get((arm, s, d))
    stats['valid'], stats['total'] = sum(valid(v) for v in table.values()), len(jobs())
    stats['invalid'] = sorted('-'.join(map(str, k)) for k, v in table.items() if not valid(v))
    out['S2'] = len(table) == len(jobs()) and stats['valid'] == len(jobs())
    main = {(s, d): get('main', s, d) for s in SEEN for d in DTS}
    if all(valid(v) for v in main.values()):
        stats['main_one_body'] = sum(one_body(v) for v in main.values())
        out['S1'] = all(one_body(v) for v in main.values())
        pl = {f'{s}-dt{d:g}': v['end']['water'] * WATER_PL for (s, d), v in main.items()}
        stats['main_water_pl'] = pl
        out['S4'] = all(80. <= v <= 130. for v in pl.values())
        ratio = {s: main[(s, .125)]['end']['water'] / main[(s, .0625)]['end']['water'] for s in SEEN}
        stats['step_water_ratio'] = ratio
        out['S3'] = all(abs(v - 1.) < .05 for v in ratio.values())
        stats['same_first_contact'] = sum(same_pair(main[(s, .125)], main[(s, .0625)]) for s in SEEN)
        out['S5'] = stats['same_first_contact'] >= 4
        stats['finest_to_one_side'] = sum(to_one_side(main[(s, .0625)]) for s in SEEN)
        out['S6'] = stats['finest_to_one_side'] >= 4
        cos = {f'{s}-dt{d:g}': (lead_body(v) or {}).get('inner_side_cos') for (s, d), v in main.items()}
        stats['inner_side_cos'] = cos
        out['S7'] = all(v is not None and v <= OPPOSITE for v in cos.values())
        near = [(lead_body(main[(1311, d)]) or {}).get('near_um') for d in DTS]
        stats['near_um_1311'] = near
        out['S12'] = all(v is not None and v > NEAR_UM for v in near)
    fresh = [get('fresh', s, .125) for s in FRESH]
    if all(valid(v) for v in fresh):
        stats['fresh_one_body'] = sum(one_body(v) for v in fresh)
        stats['fresh_to_one_side'] = sum(to_one_side(v) for v in fresh)
        out['S8'] = stats['fresh_one_body'] == 5
        out['S9'] = stats['fresh_to_one_side'] >= 4
    for arm, label in (('open', 'S10'), ('tension05', 'S11')):
        pairs = [(get(arm, s, .125), get('main', s, .125)) for s in SEEN]
        if not all(valid(a) and valid(b) for a, b in pairs):
            continue
        ratio = [b['end']['water'] / a['end']['water'] for a, b in pairs]              # main over arm
        stats[f'main_over_{arm}_water'] = ratio
        if arm == 'open':
            stats['open_surface_area_max'] = [a['surface_area_max'] for a, _ in pairs]
            out[label] = all(one_body(a) for a, _ in pairs) and all(abs(v - 1.) < .05 for v in ratio)
        else:
            stats['tension_same_first_contact'] = sum(same_pair(a, b) for a, b in pairs)
            out[label] = stats['tension_same_first_contact'] == 5 and all(1. <= v <= 1.08 for v in ratio)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_shell_cavity.py', ROOT / 'reviews/2026-12-07-claude-shell-cavity-verify.py']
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
    """One full run outside the registered grid, through promotion, read-out, summary and scoring; no outcome printed."""
    begin = time.monotonic()
    job = dict(arm='open', seed=1316, dt=.5)
    out = summarize(simulate(job, end=23.))
    out['job'] = job
    json.loads(json.dumps(out))
    assert out['end']['t'] == 23. and set(out['ledger']) >= {'residual_abs', 'influx', 'efflux'}
    assert all(set(BODY_KEYS) <= set(b) for r in out['trace'] for b in r['bodies'])
    out['end']['t'] = END
    for r in out['trace']:
        r['t'] = END
    score({key(j): dict(out, job=j) for j in jobs()})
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
