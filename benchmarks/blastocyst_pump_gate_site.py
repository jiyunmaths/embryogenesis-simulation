"""Pump gate and cavity site: does a polarity-based pump gate move the selected contact?

Protocol: docs/blastocyst_pump_gate_site_protocol.md.  Successor of
blastocyst-nucleation-race-v1 on the same saved t = 17.75 contact networks, with the same
network, seed and pump size.  Only the pump gate s_i changes:

    supply    seal x supply field (the archived gate; reference)
    uniform   1 on every contact
    polar     0.5 x (number of outer cells on the contact): outer-outer 1, outer-inner 0.5, inner-inner 0
    basal     outer-inner 1, outer-outer 0.5, inner-inner 0   (hypothetical basal enrichment)

Commands: check, register, run, score.
"""
import argparse
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import blastocyst_nucleation_race as race

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-pump-gate-site-v1'
OUT = race.OUT.parent / STUDY
SOURCE = race.SOURCE
PROTOCOL = ROOT / 'docs/blastocyst_pump_gate_site_protocol.md'
SEEDS = race.SEEDS
GATES = ('supply', 'uniform', 'polar', 'basal')
GAPS_NM = (50., 20.)
PRIMARY_GAP = 50.
RAMP_S = 3600.
MARKS = (1000.,)                       # 1 pL: the lens law's range
A0 = 1.
RTOLS = (1e-6, 1e-8)
FORECASTS = dict(G1=.80, G2=.55, G3=.60, G4=.80, G5=.75, G6=.40, G7=.60)
SELECT_SHARE = .8


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(seed):
    snap = race.load(seed)
    pairs = json.loads((SOURCE / 'runs' / f'{seed}.json').read_text())['stages'][race.STAGE]['pairs']
    assert len(pairs) == len(snap['area_um2'])
    snap['pairs'] = pairs
    return snap


def contact_types(pairs, rim):
    """0 inner-inner, 1 outer-inner, 2 outer-outer.  A cell is outer if it is on any rim contact."""
    outer = {c for pair, r in zip(pairs, rim) if r for c in pair}
    return np.array([sum(c in outer for c in pair) for pair in pairs]), outer


def gate(name, snap, kind):
    if name == 'supply':
        return float(snap['seal_factor']) * snap['supply']
    if name == 'uniform':
        return np.ones(len(kind))
    if name == 'polar':
        return .5 * kind
    if name == 'basal':
        return np.array([0., 1., .5])[kind]
    raise ValueError(name)


class Race(race.Race):
    """The race integrator with the volume marks checked at every restart (fix of the v1 stop flaw)."""

    def run(self):
        t = self.first_opening()
        self.peak, self.ever, reason = 0, set(), 'no opening'
        if t is None:
            return self.summary(self.end, reason)
        pending = list(self.marks)
        while True:
            self.open_ready(t)
            self.ever.update(np.flatnonzero(self.opened).tolist())
            self.peak = max(self.peak, int(self.opened.sum()))
            while pending and np.exp(self.logv[self.opened]).sum() >= pending[0]:
                self.record(f'{pending.pop(0):g}', t)
            if not pending:
                reason = 'volume reached'
                break
            if len(self.events) > race.MAX_EVENTS:
                reason = 'event limit'
                break
            o = self.o.copy()

            def rhs(time, y):
                return self.flow(time, y)[0] / np.exp(y)

            def opening(time, y):
                pu = self.flow(time, y)[1]
                return float(self.margin(pu).max()) if len(pu) else -1.
            opening.terminal, opening.direction = True, 1.

            def closing(time, y):
                return float(y.min() - np.log(self.vseed)) + 1e-9
            closing.terminal, closing.direction = True, -1.

            def filled(time, y, target=pending[0]):
                return float(np.exp(y).sum() - target)
            filled.terminal, filled.direction = True, 1.

            stop = next(x for x in (self.ramp, self.end) if x > t * (1 + 1e-12))
            sol = race.solve_ivp(rhs, (t, stop), self.logv[o], method='BDF', rtol=self.rtol, atol=1e-9,
                                 events=(opening, closing, filled))
            if sol.status < 0:
                reason = 'integrator failed'
                break
            t = float(sol.t[-1])
            self.logv[o] = sol.y[:, -1]
            if sol.status == 1 and len(sol.t_events[2]):     # the root can sit a rounding below the mark
                self.record(f'{pending.pop(0):g}', t)
            if sol.status == 0 and stop >= self.end:
                reason = 'time limit'
                break
            if sol.status == 1 and len(sol.t_events[1]) and not len(sol.t_events[2]):
                i = o[int(np.argmin(self.logv[o]))]
                self.opened[i] = False
                self.logv[i] = np.log(self.vseed)
                self.events.append((t, 'close', int(i)))
                self.prepare()
                if not self.opened.any():
                    restart = self.reopen_time(t)
                    if restart is None:
                        reason = 'all closed'
                        break
                    t = restart
        return self.summary(t, reason)

    def reopen_time(self, t):
        """With nothing open the seed network is linear in Pi again: time of the next opening, if any."""
        first = self.first_opening()
        if first is None:
            return None
        if first <= t:                                   # already above threshold at the current level
            return t if self.level(t) >= self.pi_max * first / self.ramp else None
        return first


def simulate(snap, name, gap_nm, rtol=RTOLS[0], ramp_s=RAMP_S, hold_s=race.HOLD_S):
    kind, outer = contact_types(snap['pairs'], snap['rim'])
    k, lap = race.network(snap, gap_nm)
    theta = 1. + race.IDENTITY_TENSION * snap['rho']
    source = gate(name, snap, kind)
    model = Race(k, lap, source, theta, A0, ramp_s, race.STALL_PA / race.opening_pressure(A0), hold_s, rtol, MARKS)
    out = model.run()
    out.update(types=[int((kind == x).sum()) for x in (0, 1, 2)], outer_cells=len(outer),
               type_radius=[float(snap['radius'][kind == x].mean()) if (kind == x).any() else None for x in (0, 1, 2)])
    mark = out['marks'].get('1000')
    out['selected'] = None
    if mark is not None and model.opened.any():
        idx = np.flatnonzero(model.opened)
        lead = int(idx[np.argmax(model.logv[idx])])
        out['selected'] = dict(contact=list(snap['pairs'][lead]), kind=int(kind[lead]), radius=float(snap['radius'][lead]),
                               theta_quantile=float((theta < theta[lead]).mean()), source=float(source[lead]),
                               share=mark['leader_share'], open=mark['open'])
    first = out.get('first')
    if first:
        i = first['contact']
        first.update(kind=int(kind[i]), radius=float(snap['radius'][i]))
    return out


# ----------------------------------------------------------------------------- jobs and scoring
def jobs():
    return [dict(seed=s, gate=g, gap=h, rtol=r) for s in SEEDS for g in GATES for h in GAPS_NM for r in RTOLS]


def name(job):
    return f"{job['seed']}-{job['gate']}-h{job['gap']:g}-r{job['rtol']:g}"


def task(job):
    begin = time.monotonic()
    try:
        result = simulate(load(job['seed']), job['gate'], job['gap'], job['rtol'])
    except Exception as error:                               # preserved as a failed run
        result = dict(error=repr(error))
    return dict(job=job, result=result, wall=time.monotonic() - begin)


def valid(r):
    return r is not None and 'error' not in r and r.get('selected') is not None


def tolerance_gate(table):
    rows = []
    for s in SEEDS:
        for g in GATES:
            for h in GAPS_NM:
                a, b = table.get((s, g, h, RTOLS[0])), table.get((s, g, h, RTOLS[1]))
                ok = valid(a) and valid(b) and a['selected']['contact'] == b['selected']['contact'] \
                    and a['ever_opened'] == b['ever_opened'] and a['selected']['open'] == b['selected']['open']
                rows.append(dict(seed=s, gate=g, gap=h, agree=bool(ok)))
    agree = sum(r['agree'] for r in rows)
    return dict(rows=rows, agree=agree, total=len(rows), passed=agree >= len(rows) - 2)


def score(table):
    def sel(seed, gate_name, gap=PRIMARY_GAP):
        r = table.get((seed, gate_name, gap, RTOLS[0]))
        return r['selected'] if valid(r) else None
    usable = [s for s in SEEDS if all(sel(s, g) is not None for g in GATES)]
    out = dict.fromkeys(FORECASTS)
    if len(usable) >= 4:
        need = 4
        single = lambda x: x['share'] >= SELECT_SHARE
        out['G1'] = all(single(sel(s, 'polar')) for s in usable)
        out['G2'] = all(sel(s, 'polar')['kind'] == 2 for s in usable)
        out['G3'] = sum(sel(s, 'basal')['kind'] == 1 for s in usable) >= need
        out['G4'] = all(sel(s, 'uniform')['theta_quantile'] <= .05 for s in usable)
        out['G5'] = sum(sel(s, 'basal')['radius'] < sel(s, 'supply')['radius'] for s in usable) >= need
        out['G6'] = sum(.60 <= sel(s, 'basal')['radius'] <= .85 for s in usable) >= need
        out['G7'] = all(single(sel(s, g)) for s in usable for g in GATES)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(usable=usable, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(race.__file__), PROTOCOL, ROOT / 'tests/test_blastocyst_pump_gate_site.py',
             SOURCE / 'registration.json'] + [SOURCE / 'snapshots' / f'{s}.npz' for s in SEEDS] \
        + [SOURCE / 'runs' / f'{s}.json' for s in SEEDS]
    return {str(p): sha256(p) for p in files}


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
    return {(r['job']['seed'], r['job']['gate'], r['job']['gap'], r['job']['rtol']): r['result'] for r in rows}


def cmd_score():
    table = load_table()
    g = tolerance_gate(table)
    summary = dict(gate=g, score=score(table) if g['passed'] else None)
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
    print(json.dumps(dict(gate={k: v for k, v in summary['gate'].items() if k != 'rows'}, score=summary['score']), indent=1))


def cmd_check():
    """Each gate once on a configuration outside the registered grid; prints timing only."""
    begin = time.monotonic()
    snap = load(1313)
    for g in GATES:
        out = simulate(snap, g, 35., ramp_s=450., hold_s=900.)
        json.dumps(out)
        assert sum(out['types']) == len(snap['pairs'])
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
