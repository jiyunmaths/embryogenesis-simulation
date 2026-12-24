"""Desk calculation: bracket a pocket's outlet conductance from measured e2 and e4 volume rates.

Reads only derived measurements already saved by other studies.  Opens no images, runs no model.
Units: volume um^3 (1 pL = 1000 um^3), time min, pressure Pa, conductance um^3 / (min Pa).
Run from the repository root:  python reviews/2026-12-03-claude-conductance-bound.py
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
E2 = json.loads((ROOT / 'archive/study-reviews/2026-12-02-pocket-growth-hydraulics/hydraulics.json').read_text())
E4 = json.loads((ROOT / 'archive/study-reviews/2026-12-03-independent-pocket-forecast/scores.json').read_text())

MU = 1.0e-3                      # Pa s, water
PRESSURES = (10.0, 30.0, 100.0, 300.0, 1000.0)      # assumed driving pressures, Pa
# unit convention of the e2 two-pocket studies: length 10 um, pressure 50 Pa, clock 6.67 min
MODEL_UNIT = 10.0 ** 3 / (50.0 * 240.0 / 36.0)       # um^3/(min Pa) per model conductance unit
G_PORT = 320.0 * math.pi                             # assumed network port conductance, model units
S_WIDE = 2.15e-6                                     # resolved wide slit relative to G_PORT


def radius(v):                    # um, sphere of volume v um^3
    return (3.0 * v / (4.0 * math.pi)) ** (1.0 / 3.0)


def area(v):
    return 4.0 * math.pi * radius(v) ** 2


def aperture_nm(g, width_over_length=1.0):
    """Parallel-plate gap h with g = (w/L) h^3 / (12 mu)."""
    si = g * 1e-18 / 60.0                             # m^3 / (Pa s)
    return 1e9 * (12.0 * MU * si / width_over_length) ** (1.0 / 3.0)


def main():
    times = E2['time_min']
    vol = {k: [[1000.0 * x for x in row] for row in v] for k, v in E2['measurements'].items()}
    out = dict(times_min=times, model_unit_um3_per_min_Pa=MODEL_UNIT)

    # --- e2: net rates over 5-30 and 30-60 min for each threshold
    def rate(th, i0, i1, pocket):
        return (vol[th][i1][pocket] - vol[th][i0][pocket]) / (times[i1] - times[i0])
    loss_a = {th: -rate(th, 2, 3, 0) for th in vol}                 # um^3/min, positive
    gain_b = {th: [rate(th, i, i + 1, 1) for i in range(4)] for th in vol}
    out['e2_A_net_loss_5_30'] = loss_a
    # --- largest observed net gain per unit area in B: used as a ceiling on pumping per area
    flux_b = {th: max(gain_b[th][i] / area(0.5 * (vol[th][i][1] + vol[th][i + 1][1])) for i in range(4)) for th in vol}
    out['e2_B_max_gain_per_area_um_per_min'] = flux_b
    j_max = max(flux_b.values())
    # --- A's total outflow lies between its net loss (no pumping into A) and net loss plus ceiling pumping
    q_lo = min(loss_a.values())
    q_hi = max(loss_a[th] + j_max * area(0.5 * (vol[th][2][0] + vol[th][3][0])) for th in vol)
    out['e2_A_outflow_bracket_um3_per_min'] = [q_lo, q_hi]
    out['e2_radii_um_primary'] = dict(A=radius(vol['1.8'][2][0]), B=radius(vol['1.8'][2][1]))

    rows = []
    for p in PRESSURES:
        g_lo, g_hi = q_lo / p, q_hi / p
        rows.append(dict(pressure_Pa=p, g_low=g_lo, g_high=g_hi, aperture_low_nm=aperture_nm(g_lo),
                         aperture_high_nm=aperture_nm(g_hi), fraction_of_port_low=g_lo / (G_PORT * MODEL_UNIT),
                         fraction_of_port_high=g_hi / (G_PORT * MODEL_UNIT)))
    out['e2_outlet_conductance_by_pressure'] = rows

    # --- what the assumed and resolved model values would imply
    g_port = G_PORT * MODEL_UNIT
    out['model'] = dict(
        port_um3_per_min_Pa=g_port, port_aperture_nm=aperture_nm(g_port),
        slit_um3_per_min_Pa=S_WIDE * g_port, slit_aperture_nm=aperture_nm(S_WIDE * g_port),
        driving_pressure_at_port_Pa=[q_lo / g_port, q_hi / g_port],
        drain_time_of_A_at_port_s={p: 60.0 * vol['1.8'][2][0] / (g_port * p) for p in PRESSURES},
        fitted_e2_path_um3_per_min_Pa=25.25 * E2['width_length_ratio'] * (aperture_to_g(50.0)),
        dominance_threshold_fraction=[0.175, 0.525])
    out['model']['fitted_e2_path_fraction_of_port'] = out['model']['fitted_e2_path_um3_per_min_Pa'] / g_port

    # --- e4: two pockets side by side for four minutes; equal-tension Laplace difference
    obs = {o['index']: [1000.0 * x for x in o['groups']['tissue']['1.8']['volumes']] for o in E4['observations']}
    idx = sorted(k for k in obs if k >= 7)
    va, vb = obs[idx[0]]
    minutes = (idx[-1] - idx[0]) / 6.0
    rate_b = (obs[idx[-1]][1] - vb) / minutes
    ra, rb = radius(va), radius(vb)
    excess = ra / rb - 1.0                  # (P_B - P_A) / P_A at equal tension
    q_max = j_max * area(vb) - rate_b       # largest B-to-A flux compatible with B's measured gain
    out['e4'] = dict(radii_um=[ra, rb], B_rate_um3_per_min=rate_b, equal_tension_pressure_excess=excess,
                     max_B_to_A_flux_um3_per_min=q_max,
                     g_AB_max_by_pocket_pressure={p: q_max / (excess * p) for p in PRESSURES})

    path = ROOT / 'reviews/2026-12-03-claude-conductance-bound.json'
    path.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def aperture_to_g(h_nm, width_over_length=1.0):
    return width_over_length * (h_nm * 1e-9) ** 3 / (12.0 * MU) * 60.0 / 1e-18


if __name__ == '__main__':
    main()
