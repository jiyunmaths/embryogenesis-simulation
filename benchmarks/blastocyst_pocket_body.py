"""Pocket body study: does a pocket represented as its own body give one persisting enclosed cavity?

Protocol: docs/blastocyst_pocket_body_protocol.md.  Live model in lens mode with pocket bodies
(embryo/pocket_body.py), zygote to t = 22, histories 1311-1315, 50 nm gap, 3% seed spread.

Arms:  body     configurations base and sealed, steps 0.125 and 0.0625, blended pressure law   (20 runs)
       lenslaw  sealed, step 0.125, bodies with the lens pressure law                          (5 runs)
       nobody   base and sealed, step 0.125, the lens model without bodies                     (10 runs)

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
STUDY = 'blastocyst-pocket-body-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_pocket_body_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
CONFIGS = dict(base=dict(seed_spread=.03), sealed=dict(seed_spread=.03, junction_barrier=2.))
DTS = (.125, .0625)
END, FRACTION, DOMINANT = 22., .8, .8
LEDGER_LIMIT_PL = 1e-4
FORECASTS = dict(B1=.65, B2=.85, B3=.90, B4=.70, B5=.70, B6=.70, B7=.50, B8=.80, B9=.70, B10=.60, B11=.80)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jobs():
    out = [dict(arm='body', seed=s, config=c, dt=d) for s in SEEDS for c in CONFIGS for d in DTS]
    out += [dict(arm='lenslaw', seed=s, config='sealed', dt=.125) for s in SEEDS]
    out += [dict(arm='nobody', seed=s, config=c, dt=.125) for s in SEEDS for c in CONFIGS]
    return out


def key(job):
    return job['arm'], job['seed'], job['config'], job['dt']


def name(job):
    return f"{job['arm']}-{job['seed']}-{job['config']}-dt{job['dt']:g}"


def settings(job):
    extra = dict(CONFIGS[job['config']])
    if job['arm'] != 'nobody':
        extra['body_fraction'] = FRACTION
    if job['arm'] == 'lenslaw':
        extra['body_pressure_law'] = 'lens'
    return extra


def simulate(job, end=END):
    from embryo import live_cavity as lc
    return lc.run(lc.LiveCavityParams.lens(seed=job['seed'], dt=job['dt'], end=end, **settings(job)))


def summarize(result):
    last = result['snapshots'][-1]
    events = result['lens_events']
    trace = [dict(t=r['t'], bodies=[dict(id=b['id'], water=b['water'], pressure_pa=b['pressure_pa'], depth=b['depth'],
                                         cells=len(b['cells']), outer_cells=b['outer_cells'], inner_cells=b['inner_cells'],
                                         inner_area_fraction=b['inner_area_fraction'], roundness=b['roundness'])
                                    for b in r['bodies']])
             for r in result.get('body_trace', []) if r['bodies']]
    return dict(end=dict(t=last['t'], water=last['water'], wet=last['wet'], share=last['share'], lead=last['lead']),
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
    """Gate: finished, solver clean, independent water ledger closed, envelope consistent, body never at the surface."""
    return (r is not None and 'error' not in r and r['end']['t'] == END and not r['status']
            and r['ledger']['residual_abs'] < LEDGER_LIMIT_PL and r['envelope_vol_error'] < 1e-9
            and r['surface_area_max'] == 0.)


def one_body(r):
    """One body holds at least DOMINANT of all pocket water at the end."""
    lead = r['end']['lead']
    return len(lead) == 1 and lead[0].startswith('B') and r['end']['share'] >= DOMINANT


def events(r, what):
    return [e for e in r['body_log'] if e['event'] == what]


def lead_body(r):
    last = r['trace'][-1]['bodies'] if r['trace'] else []
    return max(last, key=lambda b: b['water']) if last else None


def score(table):
    out, stats = dict.fromkeys(FORECASTS), {}
    get = lambda arm, s, c, d: table.get((arm, s, c, d))
    body = {k: v for k, v in table.items() if k[0] == 'body'}
    stats['valid'] = sum(valid(v) for v in table.values())
    stats['total'] = len(jobs())
    out['B11'] = len(table) == len(jobs()) and stats['valid'] == len(jobs())
    body_ok = len(body) == 20 and all(valid(v) for v in body.values())
    if body_ok:
        single = {k: one_body(v) for k, v in body.items()}
        stats['one_body'] = sum(single.values())
        stats['not_one_body'] = sorted('-'.join(map(str, k[1:])) for k, v in single.items() if not v)
        out['B1'] = all(single.values())
        promoted = {k: events(v, 'promoted') for k, v in body.items()}
        stats['runs_with_promotion'] = sum(bool(v) for v in promoted.values())
        stats['promotion_causes'] = sorted({e['cause'] for v in promoted.values() for e in v})
        stats['first_promotion_pl'] = sorted(round(v[0]['water_pl'], 3) for v in promoted.values() if v)
        out['B3'] = all(promoted.values())
        out['B4'] = out['B3'] and stats['promotion_causes'] == ['size']
        extra = {k: len(events(v, 'merged')) + len(events(v, 'closed')) + v['failed_promotions'] + max(len(promoted[k]) - 1, 0)
                 for k, v in body.items()}
        stats['runs_with_extra_body_events'] = sum(n > 0 for n in extra.values())
        out['B5'] = all(n == 0 for n in extra.values())
        ratio, same = {}, {}
        for s in SEEDS:
            for c in CONFIGS:
                a, b = get('body', s, c, DTS[0]), get('body', s, c, DTS[1])
                ratio[f'{s}-{c}'] = a['end']['water'] / b['end']['water']
                same[f'{s}-{c}'] = (a['first'] is not None and b['first'] is not None
                                    and sorted(a['first']['pair']) == sorted(b['first']['pair']))
        stats['step_water_ratio'] = ratio
        stats['same_first_contact'] = sum(same.values())
        out['B6'] = all(abs(v - 1.) < .03 for v in ratio.values())
        out['B7'] = sum(same.values()) >= 8
        leads = {k: lead_body(v) for k, v in body.items()}
        if all(v is not None for v in leads.values()):
            stats['lead_depth'] = sorted(round(v['depth'], 3) for v in leads.values())
            stats['lead_inner_outer'] = sorted((v['inner_cells'], v['outer_cells']) for v in leads.values())
            out['B9'] = all(v['inner_cells'] >= 1 and v['outer_cells'] >= 1 for v in leads.values())
            out['B10'] = all(.4 <= v['depth'] <= .7 for v in leads.values())
        else:
            out['B9'] = out['B10'] = False
    target = [get('body', 1312, 'sealed', d) for d in DTS]
    if all(valid(r) for r in target):
        out['B2'] = all(one_body(r) for r in target)
    law = [(get('lenslaw', s, 'sealed', .125), get('body', s, 'sealed', .125)) for s in SEEDS]
    if all(valid(a) and valid(b) for a, b in law):
        stats['law_water_ratio'] = [b['end']['water'] / a['end']['water'] for a, b in law]
        out['B8'] = all(abs(v - 1.) < .05 for v in stats['law_water_ratio'])
    plain = {k: v for k, v in table.items() if k[0] == 'nobody' and valid(v)}
    stats['nobody_single_pocket'] = sum(v['end']['wet'] >= 1 and v['end']['share'] >= DOMINANT for v in plain.values())
    stats['nobody_valid'] = len(plain)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', ROOT / 'embryo/lens_hydraulics.py', ROOT / 'embryo/pocket_body.py',
             ROOT / 'embryo/extracellular_amount.py', ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             PROTOCOL, ROOT / 'tests/test_blastocyst_pocket_body.py']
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
    job = dict(arm='body', seed=1316, config='sealed', dt=.5)
    out = summarize(simulate(job, end=21.5))
    json.loads(json.dumps(out))
    assert out['end']['t'] == 21.5 and set(out['ledger']) >= {'residual_abs', 'influx'}
    out['end']['t'] = END
    score({key(j): out for j in jobs()})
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
