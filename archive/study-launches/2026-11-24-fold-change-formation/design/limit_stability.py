import time,numpy as np
from benchmarks.stage_response import own_level_formation_check as O
t=time.time(); d=O.prepare(); circ,err=O.load_circuit(); lims=[O.all_limits(circ,d,seed=s) for s in (9,10,11,12)]; co=O.all_limits(circ,d,level=1)
print(round(time.time()-t))
for g in lims[0]:
    print(g,'founder rel', [r.round(3).tolist() for r in O.relative_noise(d,float(g.split('_')[0][5:]))]); print('   ',[{k:round(l[g][k],3) for k in O.CLASSES} for l in (*lims,co)])
print('max seed gap',max(O.limit_gap(lims[0],l) for l in lims[1:]),'coarse',O.limit_gap(lims[0],co))
