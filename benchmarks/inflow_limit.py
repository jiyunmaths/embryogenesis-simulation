"""Inflow-limit study: explicit physical limits on cavity water inflow in a reduced one-cavity preparation.

Protocol: docs/inflow_limit_protocol.md.  One spherical cavity inside the shell envelope of the live model, with
solute carried explicitly.  State: water V (um^3) and solute as osmotic content S = RT * osmoles (Pa um^3).

    dV/dt = A Lp (S/V - PI0 - P(V)) - G P(V)
    dS/dt = pump - A Ps (S/V - PI0)

P(V) is the shell envelope plus the cavity's own Laplace term; A = a V^b is the effective membrane area fitted
once to the live model's measured-permeability arm (one-clock-v1, `clock`).  Arms:

    measured   the live law, measured Lp          (algebraic limit: dV/dt = A Lp (s L - P))
    fitted     the live law, Lp / 8.6             (the fitted stand-in this study tries to replace)
    leak-lo/hi pump-leak, pump per area at the literature range ends, stall pressure kept at 1,990 Pa
    leak-cal   pump-leak, pump per area solved for 200 pL at 12 h
    water-cal  live law plus a junction water leak G, solved for 200 pL at 12 h
    cap-cal    fixed pump capacity per embryo (not per area), no solute leak, solved for 200 pL at 12 h

Units um, s, Pa.  CPU only, runs in seconds.
"""
import argparse, hashlib, json, sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'inflow-limit-v1'
BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, LIVE = BENCH / STUDY, BENCH / 'one-clock-v1/runs'
PROTOCOL = ROOT / 'docs/inflow_limit_protocol.md'
VERIFIER = ROOT / 'reviews/2026-12-09-claude-inflow-limit-verify.py'
TEST = ROOT / 'tests/test_inflow_limit_study.py'
SEEDS = (1311, 1312, 1313, 1314, 1315)

LP, LIMIT, STALL, RAMP, UNIT = .9e-6, 8.6, 1990., 3600., 5760.     # um/s/Pa; fitted factor; Pa; s; s per model unit
R_DRY, T0, KA, WALL = 40., 400., 40000., 340.                      # um; Pa um; Pa um; Pa um (0.34 mN/m)
PI0 = 300. * 8.314 * 310.15                                        # bath osmotic pressure, Pa (300 mOsm, 37 C)
RT = 8.314 * 310.15                                                # Pa m^3 / mol
PUMP_RANGE = (.4e-6, 1.6e-6)                                       # osmol m^-2 s^-1 (calibration note, 6 Dec)
CELLS, CYCLES, PER_CYCLE, PUMPS_MAX = 30, 100., 2., 1e6            # pumping cells; cycles/s; osmoles per cycle; per cell
HOUR, HORIZON, V0 = 3600., 30., 1000.                              # s; h; um^3 (1 pL at promotion)
TARGET, WINDOW, CONTINUE = 200., (130., 270.), 1.3                 # pL at 12 h; pL; V(24 h) / V(12 h)
P_MAX, DC_MAX, BUDGET, TOL = 2000., .05, 1e-6, .15
FORECASTS = dict(W1=.50, W2=.90, W3=.75, W4=.80, W5=.70, W6=.65, W7=.60, W8=.45)
AVOGADRO = 6.022e23


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pressure(v):
    """Shell envelope plus the cavity's own Laplace pressure (Pa) at water volume v (um^3)."""
    stretch = np.cbrt(1. + v / (4. * np.pi * R_DRY ** 3 / 3.))
    return 2. * (T0 + KA * (stretch ** 2 - 1.)) / (R_DRY * stretch) + 2. * WALL / np.cbrt(3. * v / (4. * np.pi))


def level(seconds):
    return min(max(seconds / RAMP, 0.), 1.)


def area(v, shape):
    return shape[0] * v ** shape[1]


def algebraic(shape, gate, lp, start, v0, times, leak=0.):
    """The live law dV/dt = A lp (gate level L - P) - leak P from (start, v0); volumes at ``times`` (s after onset)."""
    def rhs(t, y):
        v = np.exp(y[0])
        p = pressure(v)
        return [(area(v, shape) * lp * (gate * level(t) * STALL - p) - leak * p) / v]
    sol = solve_ivp(rhs, (start, max(times)), [np.log(v0)], method='LSODA', rtol=1e-9, atol=1e-11, t_eval=sorted(times))
    return dict(zip(sol.t.tolist(), np.exp(sol.y[0]).tolist()))


def simulate(shape, gate, *, lp=LP, pump_area=0., pump_total=0., ps=None, leak=0., hours=HORIZON, scale=1.):
    """Explicit-solute run from onset.  ``pump_area`` Pa um/s per area, ``pump_total`` Pa um^3/s, ``ps`` um/s
    (None: the algebraic live law).  ``scale`` multiplies the pump (a halved-pump arm).  Returns a table."""
    end = hours * HOUR
    if ps is None:
        def rhs(t, y):
            v = np.exp(y[0])
            p = pressure(v)
            gain, loss = area(v, shape) * lp * (scale * gate * level(t) * STALL - p), leak * p
            if v <= V0 and gain < loss:                           # a pocket at its seed size does not shrink further
                gain = loss = 0.
            return [(gain - loss) / v, gain, loss, 0., 0.]
        y0 = [np.log(V0), 0., 0., 0., 0.]
    else:
        def rhs(t, y):
            v, s = np.exp(y[0]), y[1]
            p, a = pressure(v), area(v, shape)
            excess = s / v - PI0
            gain, loss = a * lp * (excess - p), leak * p
            if v <= V0 and gain < loss:
                gain = loss = 0.
            pump = scale * level(t) * (gate * a * pump_area + pump_total)
            out = a * ps * excess
            return [(gain - loss) / v, pump - out, gain, loss, pump, out]
        y0 = [np.log(V0), V0 * (PI0 + pressure(V0)), 0., 0., 0., 0.]
    grid = np.linspace(0., end, int(hours * 4) + 1)
    sol = solve_ivp(rhs, (0., end), y0, method='Radau', rtol=1e-10, atol=1e-10, t_eval=grid, max_step=600.)
    if sol.status < 0:
        return dict(status='integrator failed')
    v = np.exp(sol.y[0])
    if ps is None:
        gain, loss = sol.y[1], sol.y[2]
        excess = np.zeros_like(v)
        solute = 0.
    else:
        gain, loss = sol.y[2], sol.y[3]
        excess = sol.y[1] / v - PI0
        solute = float(abs(sol.y[1][-1] - y0[1] - sol.y[4][-1] + sol.y[5][-1]) / max(sol.y[4][-1], sol.y[5][-1], y0[1] * 1e-6))
    water = float(abs(v[-1] - V0 - gain[-1] + loss[-1]) / max(gain[-1], 1e-30))
    return dict(status='completed', hours=(grid / HOUR).tolist(), water_pl=(v / 1000.).tolist(),
                pressure_pa=pressure(v).tolist(), excess_fraction=(excess / PI0).tolist(),
                water_budget=water, solute_budget=solute, influx_pl=float(gain[-1] / 1000.), leak_pl=float(loss[-1] / 1000.))


def at(table, hour):
    return float(np.interp(hour, table['hours'], table['water_pl']))


def live(variant, seed):
    run = json.loads((LIVE / f'{variant}-control-{seed}.json').read_text())
    born = next(e for e in run['body_log'] if e['event'] == 'promoted')
    onset = 9.125 if variant == 'early' else 18.
    rows = [(h['t'], h['water_pl']) for h in run['history'] if h['t'] > born['t'] + 1e-9]
    return dict(start=(born['t'] - onset) * UNIT, v0=born['water_pl'] * 1000.,
                seconds=[(t - onset) * UNIT for t, _ in rows], water=[w * 1000. for _, w in rows])


def fit(seeds=SEEDS, every=4):
    """Effective area a V^b and pump gate from the measured-permeability arm of the live model."""
    data = [live('clock', k) for k in seeds]

    def residual(x):
        shape, gate, out = (np.exp(x[0]), x[1]), x[2], []
        for d in data:
            pick = list(range(0, len(d['seconds']), every))
            model = algebraic(shape, gate, LP, d['start'], d['v0'], [d['seconds'][i] for i in pick])
            out += [np.log(model[d['seconds'][i]] / d['water'][i]) for i in pick]
        return out
    best = least_squares(residual, [np.log(5.), .667, 1.], bounds=([-5., .2, .5], [8., 1.2, 1.2]))
    return dict(a=float(np.exp(best.x[0])), b=float(best.x[1]), gate=float(best.x[2]),
                rms=float(np.sqrt(np.mean(np.square(best.fun)))))


def fidelity(shape, gate, seeds=SEEDS):
    """The fitted reduction against two live arms it was not fitted to."""
    rows = []
    for variant in ('limited', 'early'):
        for k in seeds:
            d = live(variant, k)
            probe = [min(d['seconds'], key=lambda s: abs(s - 12. * HOUR)), d['seconds'][-1]]
            model = algebraic(shape, gate, LP / LIMIT, d['start'], d['v0'], probe)
            rows.append(dict(variant=variant, seed=k, hours=[s / HOUR for s in probe],
                             live_pl=[d['water'][d['seconds'].index(s)] / 1000. for s in probe],
                             reduced_pl=[model[s] / 1000. for s in probe]))
    for r in rows:
        r['error'] = [abs(a / b - 1.) for a, b in zip(r['reduced_pl'], r['live_pl'])]
    return rows


def solve(make, low, high):
    """The parameter at which the 12 h volume equals TARGET (log-scale bisection)."""
    f = lambda x: at(make(np.exp(x)), 12.) - TARGET
    return float(np.exp(brentq(f, np.log(low), np.log(high), xtol=1e-10)))


def pumps_per_cell(pump_total):
    """Sodium pumps per cell needed for a total supply ``pump_total`` (Pa um^3/s)."""
    return pump_total * 1e-18 / RT * AVOGADRO / (PER_CYCLE * CYCLES * CELLS)


def arms(shape, gate):
    ps = lambda q: q / STALL                                    # keeps the stall pressure RT j_s / P_s at 1,990 Pa
    q = lambda js: js * RT * 1e6                                # osmol m^-2 s^-1 -> Pa um/s
    leak = lambda x, **kw: simulate(shape, gate, pump_area=x, ps=ps(x), **kw)
    water = lambda x, **kw: simulate(shape, gate, leak=x, **kw)
    cap = lambda x, **kw: simulate(shape, gate, pump_total=x, ps=0., **kw)
    q_cal = solve(leak, q(1e-10), q(1e-4))
    g_cal = solve(water, 1e-9, 1e3)
    j_cal = solve(cap, 1e2, 1e9)
    out = {'measured': dict(run=simulate(shape, gate), half=simulate(shape, gate, scale=.5)),
           'fitted': dict(run=simulate(shape, gate, lp=LP / LIMIT), half=simulate(shape, gate, lp=LP / LIMIT, scale=.5)),
           'leak-lo': dict(run=leak(q(PUMP_RANGE[0])), pump_osmol_m2_s=PUMP_RANGE[0]),
           'leak-hi': dict(run=leak(q(PUMP_RANGE[1])), pump_osmol_m2_s=PUMP_RANGE[1]),
           'leak-cal': dict(run=leak(q_cal), half=leak(q_cal, scale=.5), pump_osmol_m2_s=q_cal / RT / 1e6,
                            solute_permeability_um_s=ps(q_cal)),
           'water-cal': dict(run=water(g_cal), half=water(g_cal, scale=.5), leak_um3_s_pa=g_cal),
           'cap-cal': dict(run=cap(j_cal), half=cap(j_cal, scale=.5), pump_osmol_s=j_cal * 1e-18 / RT,
                           pumps_per_cell=pumps_per_cell(j_cal))}
    return out


def gates(name, arm):
    r = arm['run']
    if r['status'] != 'completed':
        return dict(budgets=False, sensible=False, growth=False, sourced=False)
    w = np.array(r['water_pl'])
    sourced = None
    if name.startswith('leak'):
        sourced = bool(PUMP_RANGE[0] <= arm['pump_osmol_m2_s'] <= PUMP_RANGE[1])
    if name == 'cap-cal':
        sourced = bool(arm['pumps_per_cell'] <= PUMPS_MAX)
    return dict(budgets=bool(r['water_budget'] <= BUDGET and r['solute_budget'] <= BUDGET),
                sensible=bool(max(r['pressure_pa']) <= P_MAX and max(np.abs(r['excess_fraction'])) <= DC_MAX
                              and np.all(np.diff(w) >= -1e-9)),
                growth=bool(WINDOW[0] <= at(r, 12.) <= WINDOW[1] and at(r, 24.) >= CONTINUE * at(r, 12.)),
                sourced=sourced)


def score(fidelity_rows, table):
    """Outcomes from the fidelity rows and {arm: dict(gates, v12, v24, parameters, excess_max)}."""
    g = lambda a: table[a]['gates']
    every = lambda a: all(v is True for v in g(a).values())
    out = {}
    out['W1'] = all(max(r['error']) <= TOL for r in fidelity_rows)
    out['W2'] = all(g(a)['budgets'] for a in table)
    out['W3'] = all(table[a]['v12'] > WINDOW[1] for a in ('leak-lo', 'leak-hi'))
    out['W4'] = table['leak-cal']['pump_osmol_m2_s'] < PUMP_RANGE[0]
    out['W5'] = table['water-cal']['v24'] < CONTINUE * table['water-cal']['v12']
    out['W6'] = every('cap-cal')
    out['W7'] = table['leak-cal']['excess_max'] * 300. < 1.          # below 1 mOsm
    out['W8'] = sum(every(a) for a in ('leak-lo', 'leak-hi', 'leak-cal', 'water-cal', 'cap-cal')) == 1
    return out


def brier(outcomes):
    return float(np.mean([(FORECASTS[k] - float(v)) ** 2 for k, v in outcomes.items()]))


def tabulate(result):
    table = {}
    for name, arm in result.items():
        r = arm['run']
        table[name] = dict(gates=gates(name, arm), v12=at(r, 12.), v24=at(r, 24.), v30=at(r, 30.),
                           pressure_end=r['pressure_pa'][-1], excess_max=float(max(np.abs(r['excess_fraction']))),
                           rate_4=(at(r, 5.) - at(r, 3.)) / 2., rate_12=(at(r, 13.) - at(r, 11.)) / 2.,
                           **{k: v for k, v in arm.items() if k not in ('run', 'half')})
        if 'half' in arm and arm['half']['status'] == 'completed':
            table[name]['half_v12'], table[name]['half_pressure_end'] = at(arm['half'], 12.), arm['half']['pressure_pa'][-1]
    return table


def pins():
    return {str(p.relative_to(ROOT)): sha256(p) for p in (Path(__file__), PROTOCOL, VERIFIER, TEST)}


def cmd_register():
    if OUT.exists():
        sys.exit(f'{OUT} exists; this study is registered once')
    OUT.mkdir(parents=True)
    live_pins = {p.name: sha256(p) for v in ('clock', 'limited', 'early') for k in SEEDS for p in [LIVE / f'{v}-control-{k}.json']}
    (OUT / 'registration.json').write_text(json.dumps(dict(study=STUDY, forecasts=FORECASTS, pins=pins(), live=live_pins), indent=1))
    print('registered', STUDY)


def cmd_run():
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        sys.exit('pinned files changed since registration')
    if (OUT / 'summary.json').exists():
        sys.exit('already run')
    f = fit()
    shape = (f['a'], f['b'])
    rows = fidelity(shape, f['gate'])
    result = arms(shape, f['gate'])
    (OUT / 'curves.json').write_text(json.dumps(result))
    table = tabulate(result)
    outcomes = score(rows, table)
    (OUT / 'summary.json').write_text(json.dumps(dict(fit=f, fidelity=rows, table=table, outcomes=outcomes,
                                                      brier=brier(outcomes), held=sum((FORECASTS[k] > .5) == v for k, v in outcomes.items())), indent=1))
    print(json.dumps(outcomes, indent=1))


def cmd_check():
    """One full pass on one history and a short horizon; prints no outcome."""
    global HORIZON
    f = fit(seeds=SEEDS[:1], every=16)
    rows = fidelity((f['a'], f['b']), f['gate'], seeds=SEEDS[:1])
    table = tabulate(arms((f['a'], f['b']), f['gate']))
    score(rows, table)
    assert all(set(t['gates']) == {'budgets', 'sensible', 'growth', 'sourced'} for t in table.values())
    print('check completed (no model outcome printed)')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('command', choices=['check', 'register', 'run'])
    dict(check=cmd_check, register=cmd_register, run=cmd_run)[parser.parse_args().command]()
