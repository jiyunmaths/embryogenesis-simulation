"""Post hoc 2: is A-B larger than a random 6/6 split of the twelve vectors? Which vectors differ? Are gains different in spread?"""
import numpy as np
from itertools import combinations
from pathlib import Path
from benchmarks.stage_response import noise_gain_settled as W, noise_gain_map as Q
out = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-gain-settled-v1'); CA, CB = Q.Cases(out/'A'), Q.Cases(out/'B')
splits = list(combinations(range(12), 6))
print('two-sided exact share of 924 splits with |dS| at least the observed (12 vectors treated as exchangeable)'); tot = []
for t in Q.tasks():
    if t[2] == 0: continue
    e = np.concatenate([np.asarray(c(t)['cls'][0][-1]).reshape(6, 8, 16) for c in (CA, CB)])
    S = lambda i: W.share_general(e[list(i)], len(i)); obs = S(range(6))-S(range(6, 12)); D = np.array([S(s)-S([j for j in range(12) if j not in s]) for s in splits]); p = (np.abs(D) >= abs(obs)-1e-12).mean(); tot.append((t, obs, p, D.std()))
for t, o, p, s in tot: print(Q.name_of(t), 'A-B %.3f' % o, 'split SD %.3f' % s, 'p %.3f' % p)
print('points with p<0.05:', sum(p < .05 for _, _, p, _ in tot), 'of', len(tot))
g = [c(('none', 100, .1))['gains'] for c in (CA, CB)]
for q, G in zip('AB', g): G = np.asarray(G).reshape(6, 8, 16)[:, 0]; print(q, 'gain SD per vector', G.std(1, ddof=1).round(3), 'mean', G.mean().round(4), 'range', G.min().round(3), G.max().round(3))
for t in (('kin2x0.5', 100, .1),):
    for q, c in (('A', CA), ('B', CB)):
        e = np.asarray(c(t)['cls'][0][-1]).reshape(6, 8, 16); print(q, t, 'S by vector', [round(W.share_general(e[[v]], 1), 2) for v in range(6)], 'N fraction', [round(float((e[v] == 0).mean()), 2) for v in range(6)])
