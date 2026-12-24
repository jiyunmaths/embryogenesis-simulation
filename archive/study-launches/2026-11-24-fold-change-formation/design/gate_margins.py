"""Build stage. Do the synthetic gates have margin? Terminal mean levels are rounded from the sorted marginals seen on 24 Nov (internal_reference.txt)."""
from benchmarks.stage_response import own_level_formation_check as O
d=O.prepare(); circ,_=O.load_circuit(); lim=O.all_limits(circ,d,1000)
mean={'NG-2':((47.,21.),4),'NG-4':((45.,95.),4),'NG-5':((76.,26.),2),'NG-7':((61.,27.),2)}
import numpy as np
for seed in (41,42):
    ok,out=O.synthetic_checks(d,lim,{u:(np.array(a),n) for u,(a,n) in mean.items()},seed=seed); print(seed,ok,out)
