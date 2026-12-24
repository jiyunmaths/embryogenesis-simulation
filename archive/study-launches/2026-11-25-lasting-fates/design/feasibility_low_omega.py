"""Feasibility probe (pilot seed 20261206): Omega 12.5 and 25, gain CV 0.30, 8 histories, 150 noisy units. Gate values only."""
import numpy as np
from benchmarks.stage_response import noise_gain_map as G
from benchmarks.stage_response import commitment_speed as M
PILOT = 20261206
for kin in ('none', 'kin2x0.5', 'vsn1x2'):
    for om in (12.5, 25):
        gains = G.gain_matrix(.30, PILOT, range(8))
        lev, cls, GN, T, st = G.integrate(kin, om, gains, range(8), PILOT, 150, 150)
        hit = max(float((b.hits/np.maximum(b.cell_steps, 1)).max()) for b in lev)
        band = float((cls[0, -1] != cls[1, -1]).mean())
        gn = float(np.abs(GN[0, -1]-GN[1, -1]).mean()/M.scale_bounds(M.factors(kin))[:2].mean())
        print(f"{kin:9s} Omega {om:5}: projection hits {hit:.4f} (limit 0.05)  fine/coarse end class {band:.4f} (0.03)  mean GN {gn:.4f} (0.03)  budget {max(b.max_budget.max() for b in lev):.1e}", flush=True)
