"""Seed-size spread and cavity site: does variation in seed radius decide the site, and where does it land?

Protocol: docs/blastocyst_seed_spread_site_protocol.md.  Successor of
blastocyst-junction-threshold-site-v1 on the same contact networks with the `polar` pump gate.
Each contact's seed radius is a_i = a0 * exp(sigma * xi_i), xi standard normal.  The opening
pressure is theta_i * P0 * a0 / a_i (lens law) and the pocket starts at its own seed volume.

Arms:  open     no junction barrier (tau = 1)
       sealed   outer-outer opening pressure doubled (tau = 2)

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
from benchmarks import blastocyst_junction_threshold_site as jt

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-seed-spread-site-v1'
OUT = pg.OUT.parent / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_seed_spread_site_protocol.md'
SEEDS = pg.SEEDS
ARMS = dict(open=1., sealed=2.)
SIGMAS = (.01, .03, .1, .3)
DRAWS = 8
GAPS_NM, PRIMARY_GAP = (50., 20.), 50.
RTOLS = (1e-6, 1e-8)
FORECASTS = dict(S1=.85, S2=.75, S3=.80, S4=.45, S5=.70, S6=.25, S7=.75, S8=.40, S9=.30)
SELECT_SHARE = .8
DEPTH = (.67, .77)
FLOOR = .80                              # thresholds at or below this count as the identity floor


class Race(jt.Race):
    """Per-contact seed volume: a pocket opens at, and closes on return to, its own seed volume."""

    def __init__(self, *args, barrier=None, logseed=None):
        super().__init__(*args, barrier=barrier)
        self.logseed = np.full(self.n, np.log(self.vseed)) if logseed is None else logseed
        self.logv = self.logseed.copy()

    def open_ready(self, t):
        changed = False
        while len(self.u):
            _, pu, _ = self.flow(t, self.logv[self.o])
            m = self.margin(pu)
            j = int(np.argmax(m))
            if m[j] < -1e-9 * self.p0:
                break
            i = self.u[j]
            self.opened[i] = True
            self.logv[i] = self.logseed[i]
            self.events.append((float(t), 'open', int(i)))
            self.prepare()
            changed = True
        return changed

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
            floor = self.logseed[o]

            def rhs(time, y):
                return self.flow(time, y)[0] / np.exp(y)

            def opening(time, y):
                pu = self.flow(time, y)[1]
                return float(self.margin(pu).max()) if len(pu) else -1.
            opening.terminal, opening.direction = True, 1.

            def closing(time, y):
                return float((y - floor).min()) + 1e-9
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
            if sol.status == 1 and len(sol.t_events[2]):
                self.record(f'{pending.pop(0):g}', t)
            if sol.status == 0 and stop >= self.end:
                reason = 'time limit'
                break
            if sol.status == 1 and len(sol.t_events[1]) and not len(sol.t_events[2]):
                i = o[int(np.argmin(self.logv[o] - floor))]
                self.opened[i] = False
                self.logv[i] = self.logseed[i]
                self.events.append((t, 'close', int(i)))
                self.prepare()
                if not self.opened.any():
                    restart = self.reopen_time(t)
                    if restart is None:
                        reason = 'all closed'
                        break
                    t = restart
        return self.summary(t, reason)


def deviates(seed, draw, n):
    """Standard normal deviates, the same for every sigma, arm and gap of one (history, draw)."""
    return np.random.default_rng([int(seed), int(draw)]).standard_normal(n)


def simulate(snap, seed, arm, sigma, draw, gap_nm, rtol=RTOLS[0], ramp_s=pg.RAMP_S, hold_s=race.HOLD_S):
    kind, _ = pg.contact_types(snap['pairs'], snap['rim'])
    k, lap = race.network(snap, gap_nm)
    theta = 1. + race.IDENTITY_TENSION * snap['rho']
    scale = np.exp(sigma * deviates(seed, draw, len(k))) if sigma > 0 else np.ones(len(k))     # a_i / a0
    barrier = theta / scale * np.where(kind == 2, ARMS[arm], 1.)
    logseed = np.log(race.seed_volume(pg.A0)) + 3. * np.log(scale)
    model = Race(k, lap, pg.gate('polar', snap, kind), theta, pg.A0, ramp_s,
                 race.STALL_PA / race.opening_pressure(pg.A0), hold_s, rtol, pg.MARKS, barrier=barrier, logseed=logseed)
    out = model.run()
    mark = out['marks'].get('1000')
    out['selected'] = None
    if mark is not None and model.opened.any():
        idx = np.flatnonzero(model.opened)
        lead = int(idx[np.argmax(model.logv[idx])])
        out['selected'] = dict(index=lead, contact=list(snap['pairs'][lead]), kind=int(kind[lead]),
                               radius=float(snap['radius'][lead]), theta=float(theta[lead]), scale=float(scale[lead]),
                               scale_rank=int((scale > scale[lead]).sum()), share=mark['leader_share'], open=mark['open'])
    out['opened_kinds'] = [int((kind[sorted(model.ever)] == x).sum()) for x in (0, 1, 2)]
    if out.get('first'):
        out['first'].update(kind=int(kind[out['first']['contact']]))
    return out


# ----------------------------------------------------------------------------- jobs and scoring
def jobs():
    out = []
    for s in SEEDS:
        for a in ARMS:
            for h in GAPS_NM:
                out.append(dict(seed=s, arm=a, sigma=0., draw=0, gap=h, rtol=RTOLS[0]))
                for x in SIGMAS:
                    out += [dict(seed=s, arm=a, sigma=x, draw=d, gap=h, rtol=RTOLS[0]) for d in range(DRAWS)]
                    out.append(dict(seed=s, arm=a, sigma=x, draw=0, gap=h, rtol=RTOLS[1]))
    return out


def key(job):
    return (job['seed'], job['arm'], job['sigma'], job['draw'], job['gap'], job['rtol'])


def name(job):
    return f"{job['seed']}-{job['arm']}-s{job['sigma']:g}-d{job['draw']}-h{job['gap']:g}-r{job['rtol']:g}"


def task(job):
    begin = time.monotonic()
    try:
        result = simulate(pg.load(job['seed']), job['seed'], job['arm'], job['sigma'], job['draw'], job['gap'], job['rtol'])
    except Exception as error:                               # preserved as a failed run
        result = dict(error=repr(error))
    return dict(job=job, result=result, wall=time.monotonic() - begin)


def valid(r):
    return r is not None and 'error' not in r and r.get('selected') is not None


def same(a, b):
    return bool(valid(a) and valid(b) and a['selected']['contact'] == b['selected']['contact']
                and a['ever_opened'] == b['ever_opened'])


def tolerance_gate(table):
    rows = [same(table.get((s, a, x, 0, h, RTOLS[0])), table.get((s, a, x, 0, h, RTOLS[1])))
            for s in SEEDS for a in ARMS for x in SIGMAS for h in GAPS_NM]
    return dict(agree=sum(rows), total=len(rows), passed=sum(rows) >= len(rows) - 4)


def reproduction_gate(table, polar, sealed):
    """sigma = 0: `open` is the pump-gate polar arm, `sealed` the junction study at tau = 2."""
    rows = [same(table.get((s, 'open', 0., 0, h, RTOLS[0])), polar.get((s, 'polar', h, RTOLS[0]))) for s in SEEDS for h in GAPS_NM]
    rows += [same(table.get((s, 'sealed', 0., 0, h, RTOLS[0])), sealed.get((s, 2., h, RTOLS[0]))) for s in SEEDS for h in GAPS_NM]
    return dict(agree=sum(rows), total=len(rows), passed=all(rows))


def score(table):
    def pool(arms, sigmas, gap=PRIMARY_GAP):
        return [table.get((s, a, x, d, gap, RTOLS[0])) for s in SEEDS for a in arms for x in sigmas for d in range(DRAWS)]

    def frac(rows, test):
        return sum(valid(r) and bool(test(r)) for r in rows) / len(rows)
    everything = pool(ARMS, SIGMAS) + pool(ARMS, SIGMAS, 20.)
    usable = frac(everything, lambda r: True)
    out, stats = dict.fromkeys(FORECASTS), dict(valid_fraction=usable)
    if usable >= .95:
        base = {s: table.get((s, 'open', 0., 0, PRIMARY_GAP, RTOLS[0])) for s in SEEDS}
        moved = [valid(r) and valid(base[s]) and r['selected']['contact'] != base[s]['selected']['contact']
                 for s in SEEDS for d in range(DRAWS) for r in [table.get((s, 'open', .01, d, PRIMARY_GAP, RTOLS[0]))]]
        single = lambda r: r['selected']['share'] >= SELECT_SHARE
        sel = lambda f: (lambda r: f(r['selected']))
        radii = sorted(r['selected']['radius'] for r in pool(['sealed'], [.03]) if valid(r))
        stats.update(
            moved=sum(moved) / len(moved),
            single_50=frac(pool(ARMS, SIGMAS[:3]), single),
            first_wins=frac(pool(ARMS, SIGMAS), lambda r: r['selected']['index'] == r['first']['contact']),
            open_oi=frac(pool(['open'], [.03]), sel(lambda c: c['kind'] == 1)),
            open_ii=frac(pool(['open'], SIGMAS[1:]), sel(lambda c: c['kind'] == 0)),
            sealed_in_band=frac(pool(['sealed'], [.03]), sel(lambda c: DEPTH[0] <= c['radius'] <= DEPTH[1])),
            sealed_median_radius=float(np.median(radii)) if radii else None,
            open_above_floor=frac(pool(['open'], [.3]), sel(lambda c: c['theta'] > FLOOR)),
            single_20=frac(pool(ARMS, [.1], 20.), single))
        out = dict(S1=stats['moved'] >= .75, S2=stats['single_50'] >= .95, S3=stats['first_wins'] >= .90,
                   S4=.20 <= stats['open_oi'] <= .60, S5=stats['open_ii'] >= .05, S6=stats['sealed_in_band'] >= .30,
                   S7=stats['sealed_median_radius'] is not None and stats['sealed_median_radius'] < DEPTH[0],
                   S8=stats['open_above_floor'] >= .30, S9=stats['single_20'] >= .50)
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(stats=stats, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), Path(jt.__file__), Path(pg.__file__), Path(race.__file__), PROTOCOL,
             ROOT / 'tests/test_blastocyst_seed_spread_site.py', pg.OUT / 'runs.json', jt.OUT / 'runs.json'] \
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
    g, rep = tolerance_gate(table), reproduction_gate(table, pg.load_table(), jt.load_table())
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
    summary = cmd_score()
    print(json.dumps(summary, indent=1))


def cmd_check():
    """Full loops on configurations outside the registered grid; prints timing only."""
    begin = time.monotonic()
    snap = pg.load(1313)
    for arm in ARMS:
        for sigma in (.05, .5):
            out = simulate(snap, 1313, arm, sigma, 99, 35., ramp_s=450., hold_s=900.)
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
