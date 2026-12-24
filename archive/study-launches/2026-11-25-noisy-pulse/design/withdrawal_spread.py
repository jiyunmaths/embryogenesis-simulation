"""Saved states of fresh-reverse-pulse-v1 only (no noise run): how different are cells at withdrawal, and do the differences follow origin?"""
import numpy as np
from benchmarks.stage_response import fresh_feedback_pulse as P
OUT = P.OUT.parent/'fresh-reverse-pulse-v1'
for d in ('sham', 'high24', 'high48', 'high72', 'low24'):
    z = np.load(OUT/f'fine_DOP853_native_{d}.npz'); o = z['origins']
    if d == 'sham': print('files', z.files, 'origins N/G/other', (o == 0).sum(), (o == 1).sum(), (o < 0).sum()); continue
    w = z['withdrawal']; x = w[:, :-1].reshape(len(w), 16, 4)/P.BOUNDS; print(d, 'pool', np.round(np.quantile(w[:, -1], (0, .5, 1)), 4))
    print('  largest within-tissue range (G,N,R,E): max over preparations', np.array2string(np.ptp(x, 1).max(0), precision=3), 'median', np.array2string(np.median(np.ptp(x, 1), 0), precision=3))
    for k, n in ((0, 'N'), (1, 'G'), (-1, 'DP/other')):
        m = np.where(o == k) if k >= 0 else np.where(o < 0); y = x[m]
        if len(y): print('  origin', n, len(y), 'mean', np.round(y.mean(0), 5), 'min', np.round(y.min(0), 5), 'max', np.round(y.max(0), 5))
    f = z['follow']; print('  classes at +0/+25/+100/+480/+1440', [np.bincount(f[t].ravel()+1, minlength=5).tolist() for t in (0, 25, 100, 480, 1440)], '(bins: -1,N,G,DP,other as coded by activity_bands)')
    L = z['ligand']; print('  pool +0,24,100,300,480,1440', np.round(np.median(L[[0, 24, 100, 300, 480, 1440]], 1), 4))
