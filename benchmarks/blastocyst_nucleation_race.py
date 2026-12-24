"""Nucleation race: pump ramp against pocket growth on the live contact network.

Protocol: docs/blastocyst_nucleation_race_protocol.md.  Dynamic successor of
blastocyst-calibrated-nucleation-v1, on that study's saved t = 17.75 snapshots.

Units: micrometres, seconds, pascals.  Pressures are relative to the cells.
    unopened contact i (seed, negligible volume):
        K_i (Pi(t) s_i P0 - p_i) + sum_j G_ij (p_j - p_i) = 0
    opened pocket o with volume v_o:
        P_o = theta_o P0 (v_seed / v_o)^(1/3)
        dv_o/dt = K_o (Pi(t) s_o P0 - P_o) + sum_j G_oj (p_j - P_o)
A contact opens (v = v_seed) when p_i reaches theta_i P0 and closes when v falls back to v_seed.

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
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-nucleation-race-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
SOURCE = OUT.parent / 'blastocyst-calibrated-nucleation-v1'
PROTOCOL = ROOT / 'docs/blastocyst_nucleation_race_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
STAGE = '17.75'
GAPS_NM = (5., 10., 20., 50.)
RAMPS_S = (60., 600., 3600., 14400.)
PRIMARY_RAMP = 3600.
HOLD_S = 14400.
MARKS_UM3 = (1000., 3000., 10000.)          # 1, 3 and 10 pL
LP = 0.9e-6                                  # um s^-1 Pa^-1
ETA = 1e-3                                   # Pa s
GAMMA = 0.5e-3 * 1e6                         # 0.5 mN/m in Pa um
ANGLE = np.deg2rad(35.)
IDENTITY_TENSION = .22
STALL_PA = 1990.                             # pump flux that just holds 2 kPa
SEED_UM = (1., .5)                           # primary, secondary
CHECK_SEED_HISTORY = 1314                    # history used for the tolerance check and the 0.5 um arm
RTOL, RTOL_FINE = 1e-6, 1e-8
MAX_EVENTS = 6000
FORECASTS = dict(D1=.70, D2=.40, D3=.80, D4=.50, D5=.60, D6=.60, D7=.50)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def seed_volume(a0):
    h = a0 * np.tan(ANGLE / 2)
    return 2. * np.pi * h * (3. * a0**2 + h**2) / 6.


def opening_pressure(a0):
    return 2. * GAMMA * np.sin(ANGLE) / a0


def load(seed, stage=STAGE):
    z = np.load(SOURCE / 'snapshots' / f'{seed}.npz')
    return {k.split('/')[1]: z[k] for k in z.files if k.startswith(stage + '/')}


def network(snap, gap_nm):
    """K per contact and the symmetric gap-conductance matrix, um^3 s^-1 Pa^-1."""
    n = len(snap['area_um2'])
    k = LP * snap['area_um2']
    a, b = snap['edge'].T
    dist = np.linalg.norm(snap['xyz_um'][a] - snap['xyz_um'][b], axis=1)
    g = (gap_nm * 1e-3)**3 * snap['length_um'] / (12. * ETA * dist)
    lap = coo_matrix((np.r_[g, g], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()
    return k, lap


class Race:
    def __init__(self, k, lap, source, theta, a0, ramp_s, pi_max, hold_s=HOLD_S, rtol=RTOL, marks=MARKS_UM3):
        self.k, self.lap, self.source, self.theta = k, lap, source, theta
        self.n = len(k)
        self.degree = np.asarray(lap.sum(axis=1)).ravel()
        self.full = (diags(k + self.degree) - lap).tocsr()
        self.p0, self.vseed = opening_pressure(a0), seed_volume(a0)
        self.ramp, self.pi_max, self.end, self.rtol = ramp_s, pi_max, ramp_s + hold_s, rtol
        self.marks = marks
        self.opened = np.zeros(self.n, bool)
        self.logv = np.full(self.n, np.log(self.vseed))
        self.events = []                       # (t, 'open'|'close', contact)
        self.mark_rows = {}

    def level(self, t):
        return self.pi_max * min(t / self.ramp, 1.)

    def prepare(self):
        self.u, self.o = np.flatnonzero(~self.opened), np.flatnonzero(self.opened)
        self.lu = splu(self.full[self.u][:, self.u].tocsc()) if len(self.u) else None
        self.l_uo = self.lap[self.u][:, self.o]
        self.l_ou = self.lap[self.o][:, self.u]
        self.l_oo = self.lap[self.o][:, self.o]

    def pocket_pressure(self, logv):
        return self.theta[self.o] * self.p0 * np.exp((np.log(self.vseed) - logv) / 3.)

    def seeds(self, t, po):
        if not len(self.u):
            return np.zeros(0)
        rhs = self.k[self.u] * self.source[self.u] * self.level(t) * self.p0
        if len(self.o):
            rhs = rhs + self.l_uo @ po
        return self.lu.solve(rhs)

    def flow(self, t, logv):
        """dv/dt of every opened pocket and the seed pressures."""
        po = self.pocket_pressure(logv)
        pu = self.seeds(t, po)
        dv = self.k[self.o] * (self.source[self.o] * self.level(t) * self.p0 - po) - self.degree[self.o] * po
        dv = dv + self.l_oo @ po + (self.l_ou @ pu if len(self.u) else 0.)
        return dv, pu, po

    def margin(self, pu):
        return pu - self.theta[self.u] * self.p0

    def open_ready(self, t):
        """Open every seed that is at or above its threshold; returns whether any opened."""
        changed = False
        while len(self.u):
            _, pu, _ = self.flow(t, self.logv[self.o])
            m = self.margin(pu)
            j = int(np.argmax(m))
            if m[j] < -1e-9 * self.p0:
                break
            i = self.u[j]
            self.opened[i] = True
            self.logv[i] = np.log(self.vseed)
            self.events.append((float(t), 'open', int(i)))
            self.prepare()
            changed = True
        return changed

    def first_opening(self):
        """Time of the first opening from the linear seed network (no pocket yet)."""
        self.prepare()
        unit = self.lu.solve(self.k * self.source * self.p0)         # pressure per unit Pi
        with np.errstate(divide='ignore'):
            need = np.where(unit > 0, self.theta * self.p0 / unit, np.inf)
        level = float(need.min())
        return None if level > self.pi_max else level / self.pi_max * self.ramp

    def record(self, name, t):
        v = np.exp(self.logv[self.opened])
        self.mark_rows[name] = dict(t=float(t), level=self.level(t), open=int(self.opened.sum()),
                                    total_um3=float(v.sum()), leader_share=float(v.max() / v.sum()) if len(v) else None,
                                    above_tenth=int((v >= .1 * v.max()).sum()) if len(v) else 0)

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
            if len(self.events) > MAX_EVENTS:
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

            def filled(time, y, target=pending[0] if pending else np.inf):
                return float(np.exp(y).sum() - target)
            filled.terminal, filled.direction = True, 1.

            stops = [x for x in (self.ramp, self.end) if x > t * (1 + 1e-12)]
            stop = stops[0]
            sol = solve_ivp(rhs, (t, stop), self.logv[o], method='BDF', rtol=self.rtol, atol=1e-9,
                            events=(opening, closing, filled))
            if sol.status < 0:
                reason = 'integrator failed'
                break
            t = float(sol.t[-1])
            self.logv[o] = sol.y[:, -1]
            if sol.status == 0:
                if stop >= self.end:
                    reason = 'time limit'
                    break
                continue
            if len(sol.t_events[2]):
                self.record(f'{pending.pop(0):g}', t)
                if not pending:
                    reason = 'volume reached'
                    break
                continue
            if len(sol.t_events[1]):
                i = o[int(np.argmin(self.logv[o]))]
                self.opened[i] = False
                self.logv[i] = np.log(self.vseed)
                self.events.append((t, 'close', int(i)))
                self.prepare()
                if not self.opened.any():
                    reason = 'all closed'
                    break
            # an opening event is handled by open_ready at the top of the loop
        return self.summary(t, reason)

    def summary(self, t, reason):
        self.record('end', t)
        opens = [e for e in self.events if e[1] == 'open']
        return dict(reason=reason, t_end=float(t), ever_opened=len(self.ever), peak_open=self.peak,
                    closures=sum(e[1] == 'close' for e in self.events), events=len(self.events),
                    first=dict(t=opens[0][0], contact=opens[0][2]) if opens else None,
                    order=[e[2] for e in opens[:10]], marks=self.mark_rows, n=self.n)


def simulate(snap, gap_nm, ramp_s, a0=SEED_UM[0], rtol=RTOL, hold_s=HOLD_S):
    k, lap = network(snap, gap_nm)
    source = float(snap['seal_factor']) * snap['supply']
    theta = 1. + IDENTITY_TENSION * snap['rho']
    race = Race(k, lap, source, theta, a0, ramp_s, STALL_PA / opening_pressure(a0), hold_s, rtol)
    out = race.run()
    i = (out['first'] or {}).get('contact')
    if i is not None:
        out['first'].update(radius=float(snap['radius'][i]), outer=bool(snap['rim'][i]))
    return out


# ----------------------------------------------------------------------------- jobs and scoring
def jobs():
    out = [dict(seed=s, gap=h, ramp=r, a0=SEED_UM[0], rtol=RTOL) for s in SEEDS for h in GAPS_NM for r in RAMPS_S]
    out += [dict(seed=CHECK_SEED_HISTORY, gap=h, ramp=r, a0=SEED_UM[0], rtol=RTOL_FINE) for h in GAPS_NM for r in RAMPS_S]
    out += [dict(seed=CHECK_SEED_HISTORY, gap=h, ramp=r, a0=SEED_UM[1], rtol=RTOL) for h in GAPS_NM for r in RAMPS_S]
    return out


def name(job):
    return f"{job['seed']}-h{job['gap']:g}-T{job['ramp']:g}-a{job['a0']:g}-r{job['rtol']:g}"


def task(job):
    begin = time.monotonic()
    try:
        result = simulate(load(job['seed']), job['gap'], job['ramp'], job['a0'], job['rtol'])
    except Exception as error:                              # preserved as a failed run
        result = dict(error=repr(error))
    return dict(job=job, result=result, wall=time.monotonic() - begin)


def valid(r):
    return r is not None and 'error' not in r and r['reason'] in ('volume reached', 'time limit', 'no opening', 'all closed')


def tolerance_gate(table):
    """Coarse and fine tolerance agree on the counts for the check history."""
    rows = []
    for h in GAPS_NM:
        for r in RAMPS_S:
            a = table.get((CHECK_SEED_HISTORY, h, r, SEED_UM[0], RTOL))
            b = table.get((CHECK_SEED_HISTORY, h, r, SEED_UM[0], RTOL_FINE))
            ok = valid(a) and valid(b) and a['ever_opened'] == b['ever_opened'] and a['peak_open'] == b['peak_open'] \
                and a['reason'] == b['reason']
            rows.append(dict(gap=h, ramp=r, agree=bool(ok),
                             coarse=None if not valid(a) else [a['ever_opened'], a['peak_open']],
                             fine=None if not valid(b) else [b['ever_opened'], b['peak_open']]))
    return dict(rows=rows, agree=sum(x['agree'] for x in rows), total=len(rows),
                passed=sum(x['agree'] for x in rows) >= len(rows) - 1)


def score(table):
    def get(seed, gap, ramp):
        r = table.get((seed, gap, ramp, SEED_UM[0], RTOL))
        return r if valid(r) else None
    out = dict.fromkeys(FORECASTS)
    T = PRIMARY_RAMP
    usable = [s for s in SEEDS if all(get(s, h, r) is not None for h in GAPS_NM for r in RAMPS_S)]
    if len(usable) >= 4:
        need = 4
        out['D1'] = all(get(s, 50., T)['ever_opened'] <= 5 for s in usable)
        out['D2'] = all(get(s, 5., T)['ever_opened'] >= .5 * get(s, 5., T)['n'] for s in usable)
        out['D3'] = all(all(get(s, a, T)['ever_opened'] >= get(s, b, T)['ever_opened']
                            for a, b in zip(GAPS_NM, GAPS_NM[1:])) for s in usable)
        out['D4'] = sum(get(s, 50., 60.)['ever_opened'] >= 2 * get(s, 50., 14400.)['ever_opened'] for s in usable) >= need
        def share(r):
            m = r['marks'].get('3000')
            return None if m is None else m['leader_share']
        out['D5'] = all(share(get(s, 50., T)) is not None and share(get(s, 50., T)) >= .8 for s in usable)
        out['D6'] = all(get(s, 10., T)['peak_open'] >= 20 for s in usable)
        out['D7'] = sum(get(s, 10., T)['closures'] >= 1 for s in usable) >= need
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(usable=usable, outcomes=out, brier=brier, scored=len(scored),
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()))


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), PROTOCOL, ROOT / 'tests/test_blastocyst_nucleation_race.py',
             SOURCE / 'registration.json', SOURCE / 'summary.json'] + [SOURCE / 'snapshots' / f'{s}.npz' for s in SEEDS]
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
    return {(r['job']['seed'], r['job']['gap'], r['job']['ramp'], r['job']['a0'], r['job']['rtol']): r['result'] for r in rows}


def cmd_score():
    table = load_table()
    gate = tolerance_gate(table)
    summary = dict(gate=gate, score=score(table) if gate['passed'] else None)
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
                          score=summary['score']), indent=1))


def cmd_check():
    """One configuration outside the registered grid, end to end; prints timing only."""
    begin = time.monotonic()
    out = simulate(load(1313, '12'), 30., 300., hold_s=600.)
    json.dumps(out)
    assert out['reason'] in ('volume reached', 'time limit', 'no opening', 'all closed', 'event limit')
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
