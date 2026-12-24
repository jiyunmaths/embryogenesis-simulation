"""Design probe (pilot seed 20261206 only): wall time per noisy unit for the noise-gain-map integrator. Prints timing and numeric gate values only."""
import time, numpy as np
from benchmarks.stage_response import noise_gain_map as G
PILOT = 20261206
for om in (25, 100):
    gains = G.gain_matrix(.15, PILOT, range(8))
    t0 = time.monotonic()
    lev, cls, GN, T, st = G.integrate('none', om, gains, range(8), PILOT, 10, 10)
    dt = time.monotonic()-t0
    hit = max(float((b.hits/np.maximum(b.cell_steps,1)).max()) for b in lev)
    print(f"Omega {om}: 8 histories x 10 noisy units {dt:.1f} s -> {dt/10/8*48:.2f} s per unit per 48 histories; hit fraction {hit:.4f}; budget {max(b.max_budget.max() for b in lev):.1e}")
