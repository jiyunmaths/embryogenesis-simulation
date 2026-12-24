"""Design check for the noise-gain repeat: time of the last class change of every cell in noise-gain-map-v1 (saved classes, t <= 300). No new simulation."""
import numpy as np
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import noise_gain_map as Q
C = Q.Cases(H.OUTROOT/'noise-gain-map-v1')
print('fine level; cells whose last class change is later than t, out of 9216 per kinetics (12 batches)')
E = [60, 70, 80, 100, 120, 150, 200, 250]
for k in Q.KINETICS:
    L = []
    for t in Q.tasks():
        if t[0] != k: continue
        c = C(t); cls, T = c['cls'][0], c['times']; d = cls[1:] != cls[:-1]
        last = np.where(d.any(0), T[1:][d.shape[0]-1-np.argmax(d[::-1], axis=0)], 0.); L.append(last.ravel())
    L = np.concatenate(L); print(k, 'n', L.size, {e: int((L > e).sum()) for e in E}, 'latest', np.sort(L)[-6:])
print('per-batch count later than 100, latest (fine)')
for t in Q.tasks():
    c = C(t); cls, T = c['cls'][0], c['times']; d = cls[1:] != cls[:-1]
    last = np.where(d.any(0), T[1:][d.shape[0]-1-np.argmax(d[::-1], axis=0)], 0.); print(Q.name_of(t), int((last > 100).sum()), last.max(), 'unresolved at 300:', int((cls[-1] > 1).sum()))
