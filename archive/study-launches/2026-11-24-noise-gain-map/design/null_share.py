"""Null of the gain share with exchangeable cells and no gain effect, for common and rare fates, with and without fixed composition; toy, no simulation output read."""
import numpy as np
from benchmarks.stage_response import noise_gain_map as M
rng = np.random.default_rng(3)
def draw(kind):
    E = np.full((48, 16), 2)
    if kind == 'fixed 8/8': 
        for h in range(48): q = rng.permutation(16); E[h, q[:8]] = 0; E[h, q[8:]] = 1
    elif kind == 'fixed 3 N, 12 G':
        for h in range(48): q = rng.permutation(16); E[h, q[:3]] = 0; E[h, q[3:15]] = 1
    elif kind == 'iid .45/.4': E = rng.choice(3, size=(48, 16), p=[.45, .40, .15])
    elif kind == 'rare N 5 of 768': E.ravel()[rng.choice(768, 5, replace=False)] = 0
    elif kind == 'rare N 20 of 768': E.ravel()[rng.choice(768, 20, replace=False)] = 0
    elif kind == 'rare N 1 of 768': E.ravel()[rng.choice(768, 1, replace=False)] = 0
    return E
for k in ('fixed 8/8', 'fixed 3 N, 12 G', 'iid .45/.4', 'rare N 20 of 768', 'rare N 5 of 768', 'rare N 1 of 768'):
    s = np.array([M.gain_share(draw(k)) for _ in range(3000)]); print(f'{k:18s} mean {s.mean():+.4f} SD {s.std():.4f}  P(|S|>0.06) {np.mean(abs(s) > .06):.4f}  0.08 {np.mean(abs(s) > .08):.4f}  0.10 {np.mean(abs(s) > .10):.4f}', flush=True)
