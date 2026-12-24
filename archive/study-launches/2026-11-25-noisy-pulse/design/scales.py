"""Pilot seed only. (1) strong fine/coarse difference while noise is on; (2) Poisson-scale noise against the residual origin difference at withdrawal (saved deterministic states); no fates."""
import importlib.util, numpy as np
s = importlib.util.spec_from_file_location('pl', __file__.replace('scales.py', 'pilot.py')); L = importlib.util.module_from_spec(s); s.loader.exec_module(L); P, R = L.P, L.R
ids, start, o = R.source('fine'); x = [start[3, :-1].reshape(16, 4).copy() for _ in range(2)]; pool = [float(start[3, -1])]*2; rng = np.random.default_rng([L.SEED, 999])
for t in range(60):
    z = rng.standard_normal((1600, 16, 3)); zc = (z[::2]+z[1::2])/np.sqrt(2)
    for lv, (zz, d) in enumerate(((z, 1), (zc, 2))): pool[lv], *_ = L.advance(x[lv], pool[lv], zz, .01, np.full(16, -1.), P.FINE*d, P.VALUES, 1600//d)
    if t in (4, 19, 59): print('t', t+1, 'max normalised fine-coarse difference', float(np.abs((x[0]-x[1])/P.BOUNDS).max()), 'pool', abs(pool[0]-pool[1]))
print('bounds', P.BOUNDS.round(3))
for d, a, b in (('high48', 0, 1), ('low24', 1, 0)):
    w = np.load(P.OUT.parent/f'fresh-reverse-pulse-v1/fine_DOP853_native_{d}.npz')['withdrawal'][:, :-1].reshape(40, 16, 4)
    ma, mb = w[o == a].mean(0), w[o == b].mean(0)
    for om in (100, 400): print(d, 'Omega', om, 'origin difference / sqrt(level/Omega) for G,N,R', ((ma-mb)[:3]/np.sqrt(ma[:3]/om)).round(3))
