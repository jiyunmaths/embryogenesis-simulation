"""Inner contacts and cavity site: what keeps a cavity from starting between two inner cells?

Protocol: docs/blastocyst_inner_contact_site_protocol.md.  Successor of blastocyst-seed-spread-site-v1
on the same contact networks, pump gate, arms and seed deviates.  Constraints on inner-inner contacts:

    none          reference (the seed-spread study)
    no-seed       inner-inner contacts carry no seed and cannot open
    gap-0.1       gap conductance of every edge touching an inner-inner contact x 0.1
    gap-0.01      ... x 0.01
    gap-0.001     ... x 0.001

Commands: check, register, run, score.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

from benchmarks import blastocyst_nucleation_race as race
from benchmarks import blastocyst_pump_gate_site as pg
from benchmarks import blastocyst_seed_spread_site as ss

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-inner-contact-site-v1'
OUT = pg.OUT.parent / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_inner_contact_site_protocol.md'
SEEDS = pg.SEEDS
ARMS = ss.ARMS
CONSTRAINTS = {'none': 1., 'no-seed': 1., 'gap-0.1': .1, 'gap-0.01': .01, 'gap-0.001': .001}
SIGMAS = (.03, .1)
DRAWS = ss.DRAWS
GAP_NM = 50.
RTOLS = (1e-6, 1e-8)
FORECASTS = dict(I1=.80, I2=.25, I3=.90, I4=.85, I5=.60, I6=.60, I7=.20, I8=.75)
SELECT_SHARE = .8
DEPTH = (.67, .77)


def inner_network(snap, kind, factor, gap_nm=GAP_NM):
    """The race network with the gap conductance of edges touching an inner-inner contact scaled."""
    k, _ = race.network(snap, gap_nm)
    n = len(k)
    a, b = snap['edge'].T
    dist = np.linalg.norm(snap['xyz_um'][a] - snap['xyz_um'][b], axis=1)
    g = (gap_nm * 1e-3)**3 * snap['length_um'] / (12. * race.ETA * dist)
    g = g * np.where((kind[a] == 0) | (kind[b] == 0), factor, 1.)
    return k, coo_matrix((np.r_[g, g], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()


def simulate(snap, seed, constraint, arm, sigma, draw, rtol=RTOLS[0], gap_nm=GAP_NM, ramp_s=pg.RAMP_S, hold_s=race.HOLD_S):
    kind, _ = pg.contact_types(snap['pairs'], snap['rim'])
    k, lap = inner_network(snap, kind, CONSTRAINTS[constraint], gap_nm)
    theta = 1. + race.IDENTITY_TENSION * snap['rho']
    scale = np.exp(sigma * ss.deviates(seed, draw, len(k)))
    barrier = theta / scale * np.where(kind == 2, ARMS[arm], 1.)
    if constraint == 'no-seed':
        barrier = np.where(kind == 0, np.inf, barrier)
    logseed = np.log(race.seed_volume(pg.A0)) + 3. * np.log(scale)
    model = ss.Race(k, lap, pg.gate('polar', snap, kind), theta, pg.A0, ramp_s,
                    race.STALL_PA / race.opening_pressure(pg.A0), hold_s, rtol, pg.MARKS, barrier=barrier, logseed=logseed)
    out = model.run()
    mark = out['marks'].get('1000')
    out['selected'] = None
    if mark is not None and model.opened.any():
        idx = np.flatnonzero(model.opened)
        lead = int(idx[np.argmax(model.logv[idx])])
        out['selected'] = dict(index=lead, contact=list(snap['pairs'][lead]), kind=int(kind[lead]),
                               radius=float(snap['radius'][lead]), theta=float(theta[lead]), scale=float(scale[lead]),
                               share=mark['leader_share'], open=mark['open'])
    out['opened_kinds'] = [int((kind[sorted(model.ever)] == x).sum()) for x in (0, 1, 2)]
    return out


# ----------------------------------------------------------------------------- jobs and scoring
def jobs():
    out = []
    for s in SEEDS:
        for c in CONSTRAINTS:
            for a in ARMS:
                for x in SIGMAS:
                    out += [dict(seed=s, constraint=c, arm=a, sigma=x, draw=d, rtol=RTOLS[0]) for d in range(DRAWS)]
                    out.append(dict(seed=s, constraint=c, arm=a, sigma=x, draw=0, rtol=RTOLS[1]))
    return out


def key(job):
    return (job['seed'], job['constraint'], job['arm'], job['sigma'], job['draw'], job['rtol'])


def name(job):
    return f"{job['seed']}-{job['constraint']}-{job['arm']}-s{job['sigma']:g}-d{job['draw']}-r{job['rtol']:g}"


def task(job):
    begin = time.monotonic()
    try:
        result = simulate(pg.load(job['seed']), job['seed'], job['constraint'], job['arm'], job['sigma'], job['draw'], job['rtol'])
    except Exception as error:                               # preserved as a failed run
        result = dict(error=repr(error))
    return dict(job=job, result=result, wall=time.monotonic() - begin)


valid, same = ss.valid, ss.same


def tolerance_gate(table):
    rows = [same(table.get((s, c, a, x, 0, RTOLS[0])), table.get((s, c, a, x, 0, RTOLS[1])))
            for s in SEEDS for c in CONSTRAINTS for a in ARMS for x in SIGMAS]
    return dict(agree=sum(rows), total=len(rows), passed=sum(rows) >= len(rows) - 5)


def reproduction_gate(table, previous):
    """`none` is the seed-spread study at 50 nm with the same deviates."""
    rows = [same(table.get((s, 'none', a, x, d, RTOLS[0])), previous.get((s, a, x, d, GAP_NM, RTOLS[0])))
            for s in SEEDS for a in ARMS for x in SIGMAS for d in range(DRAWS)]
    return dict(agree=sum(rows), total=len(rows), passed=all(rows))


def score(table):
    def pool(cons, arms, sigmas):
        return [table.get((s, c, a, x, d, RTOLS[0])) for s in SEEDS for c in cons for a in arms for x in sigmas for d in range(DRAWS)]

    def frac(rows, test):
        return sum(valid(r) and bool(test(r)) for r in rows) / len(rows)
    sel = lambda f: (lambda r: f(r['selected']))
    inner = sel(lambda c: c['kind'] == 0)
    everything = pool(CONSTRAINTS, ARMS, SIGMAS)
    stats = dict(valid_fraction=frac(everything, lambda r: True))
    out = dict.fromkeys(FORECASTS)
    if stats['valid_fraction'] >= .95:
        radii = sorted(r['selected']['radius'] for r in pool(['gap-0.01'], ['sealed'], [.03]) if valid(r))
        ref = [(table.get((s, 'none', 'open', .03, d, RTOLS[0])), table.get((s, 'gap-0.01', 'open', .03, d, RTOLS[0])))
               for s in SEEDS for d in range(DRAWS)]
        ref = [(a, b) for a, b in ref if valid(a) and valid(b) and a['selected']['kind'] != 0]
        stats.update(
            inner={c: {str(x): frac(pool([c], ARMS, [x]), inner) for x in SIGMAS} for c in CONSTRAINTS},
            single=frac(everything, sel(lambda c: c['share'] >= SELECT_SHARE)),
            no_seed_open_oi=frac(pool(['no-seed'], ['open'], [.03]), sel(lambda c: c['kind'] == 1)),
            sealed_median_radius=float(np.median(radii)) if radii else None,
            sealed_in_band=frac(pool(['gap-0.01'], ['sealed'], [.03]), sel(lambda c: DEPTH[0] <= c['radius'] <= DEPTH[1])),
            compared=len(ref), changed=sum(a['selected']['contact'] != b['selected']['contact'] for a, b in ref))
        out = dict(I1=stats['inner']['gap-0.1']['0.03'] == 0., I2=stats['inner']['gap-0.1']['0.1'] >= .025,
                   I3=stats['inner']['gap-0.01']['0.03'] == 0. and stats['inner']['gap-0.01']['0.1'] == 0.,
                   I4=stats['single'] >= .95, I5=.30 <= stats['no_seed_open_oi'] <= .55,
                   I6=stats['sealed_median_radius'] is not None and stats['sealed_median_radius'] >= .58,
                   I7=stats['sealed_in_band'] >= .30,
                   I8=None if len(ref) < 20 else stats['changed'] / len(ref) <= .30)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(ss.__file__), Path(pg.__file__), Path(race.__file__), PROTOCOL,
             ROOT / 'tests/test_blastocyst_inner_contact_site.py', ss.OUT / 'runs.json'] \
        + [pg.SOURCE / 'snapshots' / f'{s}.npz' for s in SEEDS] + [pg.SOURCE / 'runs' / f'{s}.json' for s in SEEDS]
    return {str(p): pg.sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS,
        jobs=len(jobs()), pins=pins()), indent=1))
    print('registered', STUDY)


def load_table():
    return {key(r['job']): r['result'] for r in json.loads((OUT / 'runs.json').read_text())}


def cmd_score():
    table = load_table()
    g, rep = tolerance_gate(table), reproduction_gate(table, ss.load_table())
    summary = dict(gate=g, reproduction=rep, score=score(table) if g['passed'] and rep['passed'] else None)
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'runs.json').exists():
        raise FileExistsError('this study has already been run')
    os.nice(19)
    rows = []
    with ProcessPoolExecutor(workers) as pool:
        for future in as_completed([pool.submit(task, j) for j in jobs()]):
            row = future.result()
            rows.append(row)
            print('finished', name(row['job']), round(row['wall'], 1), row['result'].get('error', ''), flush=True)
    rows.sort(key=lambda r: name(r['job']))
    (OUT / 'runs.json').write_text(json.dumps(rows, indent=1))
    print(json.dumps(cmd_score(), indent=1))


def cmd_check():
    """Full loops on configurations outside the registered grid; prints timing only."""
    begin = time.monotonic()
    snap = pg.load(1313)
    for constraint in CONSTRAINTS:
        out = simulate(snap, 1313, constraint, 'sealed', .05, 99, gap_nm=35., ramp_s=450., hold_s=900.)
        json.dumps(out)
        assert sum(out['opened_kinds']) == out['ever_opened']
    print(f'check completed in {time.monotonic() - begin:.1f} s (no outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
