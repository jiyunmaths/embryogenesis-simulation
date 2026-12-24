import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/496707558058/scratchpad/screen')
from bess import P, run, classify
def stats(p, seeds=range(20), **kw):
    out = []
    for s in seeds:
        t, y = run(p, s, **kw); c = classify(y[0, :, -1], y[1, :, -1])
        out.append([(c==1).mean(), (c==-1).mean(), (c==0).mean()])
    a = np.array(out)*100; return a.mean(0), a.std(0)
m, sd = stats(P)
print(f'WT       Epi {m[0]:.1f}±{sd[0]:.1f}  PrE {m[1]:.1f}±{sd[1]:.1f}  ICM {m[2]:.1f}±{sd[2]:.1f}   (paper: 42.0±4.2 / 46.4±4.7 / 11.6±6.2)')
p = dict(P, vsg1=1.022, vsg2=.85)
m, sd = stats(p)
print(f'Gata6 85% Epi {m[0]:.1f}±{sd[0]:.1f}  PrE {m[1]:.1f}±{sd[1]:.1f}  ICM {m[2]:.1f}±{sd[2]:.1f}   (paper: PrE 30.1±5.4)')
m, sd = stats(P, T=200.)
print(f'WT T=200 Epi {m[0]:.1f}  PrE {m[1]:.1f}  ICM {m[2]:.1f}')
