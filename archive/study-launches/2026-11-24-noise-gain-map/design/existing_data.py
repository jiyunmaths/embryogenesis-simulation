"""Design-stage reading of commitment-speed-v1 outputs (already scored). a, b and c share noise streams (a, b) and gains (b, c) for the same history.
Corr = within-history correlation of the N indicator (and of the G indicator), histories with both lineages; 1 = same fate pattern, 0 = unrelated."""
import numpy as np
from benchmarks.stage_response import commitment_speed as M
C = M.Cases('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-speed-v1')
def corr(x, y, shift=0):
    num = den1 = den2 = 0.
    for h in range(24):
        for k in (0, 1):
            a, b = (x[h] == k).astype(float), (y[(h+shift) % 24] == k).astype(float); a -= a.mean(); b -= b.mean(); num += (a*b).sum(); den1 += (a*a).sum(); den2 += (b*b).sum()
    return num/np.sqrt(den1*den2) if den1*den2 > 0 else np.nan
print('kinetics   same gains, noise vs none (b,c) | same noise, gain vs none (a,b) | null: other history (b,c) (a,b) | N count var/binomial: a b c | G: a b c | mean N count a b c')
for k in M.KINETICS:
    a, b, c = (C((k, v, 'main'))['cls'][0][-1] for v in 'abc')
    vr = lambda e, kk: (np.var((e == kk).sum(1), ddof=1)/max(1e-9, 16*(e == kk).mean()*(1-(e == kk).mean())))
    print(f'{k:10s} {corr(b,c):.2f} | {corr(a,b):.2f} | {np.mean([corr(b,c,s) for s in range(1,24)]):.2f} {np.mean([corr(a,b,s) for s in range(1,24)]):.2f} | {vr(a,0):.2f} {vr(b,0):.2f} {vr(c,0):.2f} | {vr(a,1):.2f} {vr(b,1):.2f} {vr(c,1):.2f} | {(a==0).sum(1).mean():.1f} {(b==0).sum(1).mean():.1f} {(c==0).sum(1).mean():.1f}')
