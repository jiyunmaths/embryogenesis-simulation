"""Design stage, circuit only: are the limits stable to seed, draws and timestep, and do they match the draft?"""
import numpy as np, time
from benchmarks.stage_response import calibrated_formation_check as F
movies,founders,tracks,everyone,anchors,jit=F.prepare(); pos,err=F.circuit_positions(); f=[len(founders[u]) for u in F.TEST]
print('anchors',anchors); print('jitter',{u:v.round(4) for u,v in jit.items()},'replay',err)
nom=[(1.,1.)]; r=lambda d:{k:round(v,4) for k,v in d.items()}
for draws in (4000,20000):
    for seed in (5,6,7):
        t=time.time(); print(draws,'seed',seed,r(F.all_limits(pos,jit,anchors,f,draws,seed,gains=nom)['N1_G1']),'%.0fs'%(time.time()-t))
    print(draws,'coarse',r(F.all_limits(pos,jit,anchors,f,draws,level=1,gains=nom)['N1_G1']))
t=time.time(); L=F.all_limits(pos,jit,anchors,f); print('grid %.0fs'%(time.time()-t))
for k,v in L.items(): print(k,r(v))
lim=L['N1_G1']; ok,fp=F.planted_recovery(lim,F.noise_sd(jit,anchors)); print('planted',ok,fp)
