"""Design stage, circuit side only. Own-entry fold change per marker, entry = mean hours 0-2, end = mean hours 14-16."""
import numpy as np
from benchmarks.stage_response import calibrated_formation_check as C
with np.load(C.CIRCUIT) as z: a=z['markers']        # level, age, half, hour, prep, cell, marker
print(a.shape)
for ai,age in enumerate(C.AGES):
    for hi,h in enumerate(C.HALF):
        p=a[0,ai,hi]; e=p[:3].mean(0).reshape(-1,2); b=p[14:].mean(0).reshape(-1,2); r=b/e
        Nf,Gf=r[:,0]<=.5,r[:,1]<=.5
        print('age',age,'half',h,'entry median N,G',np.median(e,0).round(2),'entry both>=.25*high',((e/C.MODEL_HIGH)>=.25).all(1).mean().round(2),
              '| fold N q05/50/95',np.quantile(r[:,0],[.05,.5,.95]).round(2),'G',np.quantile(r[:,1],[.05,.5,.95]).round(2),
              '| frac G falls<=.5, N does not: %.3f  N falls, G does not: %.3f  both rise>=1.25: %.3f  both within .8-1.25: %.3f'%((Gf&~Nf).mean(),(Nf&~Gf).mean(),((r>=1.25).all(1)).mean(),(((r>.8)&(r<1.25)).all(1)).mean()))
