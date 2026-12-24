"""Feasibility probe (pilot seed 20261206): kin2x0.5, Omega 25, gain CV 0.30 and 0.15, 48 histories, 150 noisy units. Gate values only."""
import numpy as np
from benchmarks.stage_response import noise_gain_map as G
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
PILOT, U = 20261206, 150
scale = M.scale_bounds(M.factors('kin2x0.5'))
for cv in (.30, .15):
    gains = G.gain_matrix(cv, PILOT, range(48))
    lev, cls, GN, T, st = G.integrate('kin2x0.5', 25, gains, range(48), PILOT, U, U)
    for li, b in enumerate(lev):
        hf = b.hits/np.maximum(b.cell_steps, 1)
        pr = (b.correction/(H.N0*U*scale)).max()
        print(f"CV {cv} level {li}: hit fraction max {hf.max():.4f} median {np.median(hf):.4f}; projection rate {pr:.2e} (limit {M.LIMITS.get('projection_rate')})", flush=True)
