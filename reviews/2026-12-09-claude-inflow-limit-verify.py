"""Independent check of inflow-limit-v1.  Written before any outcome was read.

Re-integrates every arm with its own equations and a different solver (BDF, linear volume, fluxes by trapezoid
on a fine grid) from the fit and calibrated parameters in summary.json, re-reads the live curves for the fidelity
rows, recomputes gates and outcomes, and compares with the scorer.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/inflow-limit-v1')
LIVE = OUT.parent / 'one-clock-v1/runs'
P = {'W1': .50, 'W2': .90, 'W3': .75, 'W4': .80, 'W5': .70, 'W6': .65, 'W7': .60, 'W8': .45}
LP, STALL, RT, C0 = .9e-6, 1990., 8.314 * 310.15, 300.
PI0 = C0 * RT


def press(v):
    x = (1. + v / (4. / 3. * np.pi * 40. ** 3)) ** (1. / 3.)
    r = (3. * v / (4. * np.pi)) ** (1. / 3.)
    return 2. * (400. + 40000. * (x * x - 1.)) / (40. * x) + 680. / r


def ramp(t):
    return float(np.clip(t / 3600., 0., 1.))


def run(a, b, gate, kind, value=0., lp=LP, hours=30.):
    """kind: 'law' (value = water leak), 'leak' (value = pump osmol/m2/s), 'cap' (value = pump osmol/s)."""
    area = lambda v: a * v ** b
    v0 = 1000.
    if kind == 'law':
        def f(t, y):
            v = max(y[0], 1e-9)
            d = area(v) * lp * (gate * ramp(t) * STALL - press(v)) - value * press(v)
            return [0. if (v <= v0 and d < 0.) else d]
        y0 = [v0]
    else:
        q = value * RT * 1e6 if kind == 'leak' else 0.
        total = value * RT * 1e18 if kind == 'cap' else 0.
        ps = q / STALL
        def f(t, y):
            v = max(y[0], 1e-9)
            ex = y[1] / v - PI0
            d = area(v) * LP * (ex - press(v))
            return [0. if (v <= v0 and d < 0.) else d, ramp(t) * (gate * area(v) * q + total) - area(v) * ps * ex]
        y0 = [v0, v0 * (PI0 + press(v0))]
    grid = np.linspace(0., hours * 3600., int(hours * 360) + 1)
    sol = solve_ivp(f, (0., grid[-1]), y0, method='BDF', rtol=1e-9, atol=1e-6, t_eval=grid, max_step=300.)
    v = sol.y[0]
    out = dict(h=grid / 3600., v=v / 1000., p=press(v))
    if kind == 'law':
        flux = np.array([area(x) * lp * (gate * ramp(t) * STALL - press(x)) - value * press(x) for t, x in zip(grid, v)])
        out['ex'] = np.zeros_like(v)
        out['solute'] = 0.
    else:
        ex = sol.y[1] / v - PI0
        flux = area(v) * LP * (ex - press(v))
        pump = np.array([ramp(t) for t in grid]) * (gate * area(v) * q + total)
        leak = area(v) * ps * ex
        out['ex'] = ex / PI0
        out['solute'] = abs(sol.y[1][-1] - y0[1] - np.trapezoid(pump - leak, grid)) / max(np.trapezoid(pump, grid), 1e-30)
    out['water'] = abs(v[-1] - v0 - np.trapezoid(flux, grid)) / max(v[-1] - v0, 1e-30)
    return out


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    a, b, gate = s['fit']['a'], s['fit']['b'], s['fit']['gate']
    t = s['table']
    spec = {'measured': ('law', 0., LP), 'fitted': ('law', 0., LP / 8.6), 'leak-lo': ('leak', .4e-6, LP), 'leak-hi': ('leak', 1.6e-6, LP),
            'leak-cal': ('leak', t['leak-cal']['pump_osmol_m2_s'], LP), 'water-cal': ('law', t['water-cal']['leak_um3_s_pa'], LP),
            'cap-cal': ('cap', t['cap-cal']['pump_osmol_s'], LP)}
    mine, worst = {}, 0.
    print('arm | V 12 h, 24 h, 30 h (pL) | end pressure Pa | max excess mOsm | budgets water, solute (trapezoid) | gates')
    for name, (kind, value, lp) in spec.items():
        r = run(a, b, gate, kind, value, lp)
        v = lambda h: float(np.interp(h, r['h'], r['v']))
        sourced = None
        if kind == 'leak':
            sourced = .4e-6 <= value <= 1.6e-6
        if kind == 'cap':
            sourced = value * 6.022e23 / (2. * 100. * 30) <= 1e6
        g = dict(budgets=bool(r['water'] < 1e-3 and r['solute'] < 1e-3),          # trapezoid accuracy, not the 1e-6 gate
                 sensible=bool(r['p'].max() <= 2000. and np.abs(r['ex']).max() <= .05 and np.all(np.diff(r['v']) >= -1e-9)),
                 growth=bool(130. <= v(12.) <= 270. and v(24.) >= 1.3 * v(12.)), sourced=sourced)
        mine[name] = dict(v12=v(12.), v24=v(24.), g=g, ex=float(np.abs(r['ex']).max()))
        worst = max(worst, abs(v(12.) / t[name]['v12'] - 1.), abs(v(24.) / t[name]['v24'] - 1.))
        print(name, '|', round(v(12.), 1), round(v(24.), 1), round(v(30.), 1), '|', round(float(r['p'][-1])), '|',
              round(300. * mine[name]['ex'], 3), '|', f"{r['water']:.1e} {r['solute']:.1e}", '|', g,
              '| scorer gates', t[name]['gates'])
    print('largest relative difference from the scorer in V(12 h), V(24 h):', f'{worst:.2e}')
    print('\nparameters:', {k: {x: v for x, v in t[k].items() if x in ('pump_osmol_m2_s', 'solute_permeability_um_s', 'leak_um3_s_pa',
                                                                         'pump_osmol_s', 'pumps_per_cell', 'half_v12', 'half_pressure_end', 'rate_4', 'rate_12')} for k in t})
    print('fit', s['fit'])
    rows = []
    print('\nfidelity: arm seed | hours | live pL | reduced pL | error')
    for r in s['fidelity']:
        live = json.loads((LIVE / f"{r['variant']}-control-{r['seed']}.json").read_text())
        onset = 9.125 if r['variant'] == 'early' else 18.
        seen = [min(live['history'], key=lambda h: abs((h['t'] - onset) * 1.6 - x))['water_pl'] for x in r['hours']]
        err = [abs(m / w - 1.) for m, w in zip(r['reduced_pl'], seen)]
        rows.append(max(err))
        print(r['variant'], r['seed'], '|', [round(x, 2) for x in r['hours']], '|', [round(x, 1) for x in seen], '|',
              [round(x, 1) for x in r['reduced_pl']], '|', [round(x, 3) for x in err])
    every = lambda n: all(x is True for k, x in mine[n]['g'].items() if k != 'budgets') and t[n]['gates']['budgets'] is True
    o = {'W1': all(x <= .15 for x in rows), 'W2': all(t[n]['gates']['budgets'] for n in t),
         'W3': mine['leak-lo']['v12'] > 270. and mine['leak-hi']['v12'] > 270., 'W4': t['leak-cal']['pump_osmol_m2_s'] < .4e-6,
         'W5': mine['water-cal']['v24'] < 1.3 * mine['water-cal']['v12'], 'W6': every('cap-cal'),
         'W7': mine['leak-cal']['ex'] * 300. < 1., 'W8': sum(every(n) for n in ('leak-lo', 'leak-hi', 'leak-cal', 'water-cal', 'cap-cal')) == 1}
    brier = float(np.mean([(P[k] - float(x)) ** 2 for k, x in o.items()]))
    print('\noutcomes', o, 'brier', round(brier, 4), 'right side', sum((P[k] > .5) == x for k, x in o.items()), 'of', len(o))
    print('matches summary.json:', o == s['outcomes'] and abs(brier - s['brier']) < 1e-12)


if __name__ == '__main__':
    main()
