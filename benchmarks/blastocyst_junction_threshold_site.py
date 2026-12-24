"""Junction threshold and cavity site: do harder-to-open outer-outer contacts move the polar-pump site inward?

Protocol: docs/blastocyst_junction_threshold_site_protocol.md.  Successor of
blastocyst-pump-gate-site-v1 on the same contact networks, with its `polar` pump gate.  The only
change: the opening threshold of every outer-outer contact is multiplied by tau.  The pocket's
lens-law pressure after opening is unchanged.

Commands: check, register, run, score.
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import blastocyst_nucleation_race as race
from benchmarks import blastocyst_pump_gate_site as pg

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-junction-threshold-site-v1'
OUT = pg.OUT.parent / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_junction_threshold_site_protocol.md'
SEEDS = pg.SEEDS
TAUS = (1., 1.25, 1.5, 1.75, 2., 2.5, 3., 4.)
GAPS_NM, PRIMARY_GAP = (50., 20.), 50.
RTOLS = (1e-6, 1e-8)
FORECASTS = dict(J1=.80, J2=.45, J3=.55, J4=.50, J5=.35, J6=.85, J7=.75, J8=.70)
SELECT_SHARE = .8
DEPTH = (.67, .77)                      # e2 blastocoel depth, as a fraction of the embryo radius


class Race(pg.Race):
    """A separate opening barrier: seeds open at barrier * p0; opened pockets follow theta as before."""

    def __init__(self, *args, barrier=None):
        super().__init__(*args)
        self.barrier = self.theta if barrier is None else barrier

    def margin(self, pu):
        return pu - self.barrier[self.u] * self.p0

    def first_opening(self):
        self.prepare()
        unit = self.lu.solve(self.k * self.source * self.p0)
        with np.errstate(divide='ignore'):
            need = np.where(unit > 0, self.barrier * self.p0 / unit, np.inf)
        level = float(need.min())
        return None if level > self.pi_max else level / self.pi_max * self.ramp


def simulate(snap, tau, gap_nm, rtol=RTOLS[0], ramp_s=pg.RAMP_S, hold_s=race.HOLD_S):
    kind, _ = pg.contact_types(snap['pairs'], snap['rim'])
    k, lap = race.network(snap, gap_nm)
    theta = 1. + race.IDENTITY_TENSION * snap['rho']
    barrier = theta * np.where(kind == 2, tau, 1.)
    source = pg.gate('polar', snap, kind)
    model = Race(k, lap, source, theta, pg.A0, ramp_s, race.STALL_PA / race.opening_pressure(pg.A0), hold_s, rtol,
                 pg.MARKS, barrier=barrier)
    out = model.run()
    mark = out['marks'].get('1000')
    out['selected'] = None
    if mark is not None and model.opened.any():
        idx = np.flatnonzero(model.opened)
        lead = int(idx[np.argmax(model.logv[idx])])
        out['selected'] = dict(contact=list(snap['pairs'][lead]), kind=int(kind[lead]), radius=float(snap['radius'][lead]),
                               theta_quantile=float((theta[kind == kind[lead]] < theta[lead]).mean()),
                               share=mark['leader_share'], open=mark['open'])
    opens = [e for e in model.events if e[1] == 'open']
    out['opened_kinds'] = [int((kind[sorted(model.ever)] == x).sum()) for x in (0, 1, 2)]
    if out.get('first'):
        out['first'].update(kind=int(kind[opens[0][2]]), radius=float(snap['radius'][opens[0][2]]))
    return out


# ----------------------------------------------------------------------------- jobs and scoring
def jobs():
    return [dict(seed=s, tau=x, gap=h, rtol=r) for s in SEEDS for x in TAUS for h in GAPS_NM for r in RTOLS]


def name(job):
    return f"{job['seed']}-tau{job['tau']:g}-h{job['gap']:g}-r{job['rtol']:g}"


def task(job):
    begin = time.monotonic()
    try:
        result = simulate(pg.load(job['seed']), job['tau'], job['gap'], job['rtol'])
    except Exception as error:                               # preserved as a failed run
        result = dict(error=repr(error))
    return dict(job=job, result=result, wall=time.monotonic() - begin)


def valid(r):
    return r is not None and 'error' not in r and r.get('selected') is not None


def tolerance_gate(table):
    rows = []
    for s in SEEDS:
        for x in TAUS:
            for h in GAPS_NM:
                a, b = table.get((s, x, h, RTOLS[0])), table.get((s, x, h, RTOLS[1]))
                ok = valid(a) and valid(b) and a['selected']['contact'] == b['selected']['contact'] \
                    and a['ever_opened'] == b['ever_opened'] and a['selected']['open'] == b['selected']['open']
                rows.append(dict(seed=s, tau=x, gap=h, agree=bool(ok)))
    agree = sum(r['agree'] for r in rows)
    return dict(rows=rows, agree=agree, total=len(rows), passed=agree >= len(rows) - 4)


def reproduction_gate(table, previous):
    """tau = 1 is the pump-gate study's polar arm: the selected contact must be the same."""
    rows = []
    for s in SEEDS:
        for h in GAPS_NM:
            for r in RTOLS:
                a, b = table.get((s, 1., h, r)), previous.get((s, 'polar', h, r))
                rows.append(bool(valid(a) and valid(b) and a['selected']['contact'] == b['selected']['contact']
                                 and a['ever_opened'] == b['ever_opened']))
    return dict(agree=sum(rows), total=len(rows), passed=all(rows))


def crossover(sel):
    """Smallest scanned tau at which the selected contact is outer-inner."""
    return next((x for x in TAUS if sel[x]['kind'] == 1), None)


def score(table, previous):
    def sel(seed, tau, gap=PRIMARY_GAP):
        r = table.get((seed, tau, gap, RTOLS[0]))
        return r['selected'] if valid(r) else None
    usable = [s for s in SEEDS if all(sel(s, x) is not None for x in TAUS)]
    out = dict.fromkeys(FORECASTS)
    star = {}
    if len(usable) >= 4:
        S = {s: {x: sel(s, x) for x in TAUS} for s in usable}
        star = {s: crossover(S[s]) for s in usable}
        out['J1'] = all(star[s] is not None and star[s] <= 2. for s in usable)
        out['J2'] = sum(star[s] is not None and star[s] <= 1.5 for s in usable) >= 4
        out['J3'] = all(S[s][x]['share'] >= SELECT_SHARE for s in usable for x in TAUS)
        out['J4'] = sum(S[s][2.5]['kind'] == 1 and DEPTH[0] <= S[s][2.5]['radius'] <= DEPTH[1] for s in usable) >= 4
        basal = {s: previous.get((s, 'basal', PRIMARY_GAP, RTOLS[0])) for s in usable}
        out['J5'] = sum(valid(basal[s]) and S[s][2.5]['contact'] == basal[s]['selected']['contact'] for s in usable) >= 3
        out['J6'] = all(star[s] is not None and all(S[s][x]['kind'] == 1 for x in TAUS if x >= star[s]) for s in usable)
        out['J7'] = all(S[s][4.]['contact'] == S[s][3.]['contact'] for s in usable)
        twenty = [sel(s, x, 20.) for s in usable for x in TAUS]
        out['J8'] = None if any(v is None for v in twenty) else all(v['share'] < SELECT_SHARE for v in twenty)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(usable=usable, crossover={str(s): v for s, v in star.items()}, outcomes=out, brier=brier,
                scored=len(scored), held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(pg.__file__), Path(race.__file__), PROTOCOL,
             ROOT / 'tests/test_blastocyst_junction_threshold_site.py', pg.OUT / 'runs.json', pg.OUT / 'registration.json'] \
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
    rows = json.loads((OUT / 'runs.json').read_text())
    return {(r['job']['seed'], r['job']['tau'], r['job']['gap'], r['job']['rtol']): r['result'] for r in rows}


def cmd_score():
    table, previous = load_table(), pg.load_table()
    g, rep = tolerance_gate(table), reproduction_gate(table, previous)
    summary = dict(gate=g, reproduction=rep, score=score(table, previous) if g['passed'] and rep['passed'] else None)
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
    summary = cmd_score()
    print(json.dumps(dict(gate={k: v for k, v in summary['gate'].items() if k != 'rows'},
                          reproduction=summary['reproduction'], score=summary['score']), indent=1))


def cmd_check():
    """Full loops on configurations outside the registered grid; prints timing only."""
    begin = time.monotonic()
    snap = pg.load(1313)
    for tau in (1.1, 1.6, 2.2, 5.):
        out = simulate(snap, tau, 35., ramp_s=450., hold_s=900.)
        json.dumps(out)
        assert sum(out['opened_kinds']) == out['ever_opened']
    print(f'check completed in {time.monotonic() - begin:.1f} s (no outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for cmd in ('check', 'register', 'score'):
        sub.add_parser(cmd)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
