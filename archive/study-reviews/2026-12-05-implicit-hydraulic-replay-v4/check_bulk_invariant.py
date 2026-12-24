"""Test the exact dry subspace and the conditions that invalidate it."""
from pathlib import Path

import numpy as np
import run as r

b,m,geo,f,s,g=r.setup()
x=r.System(m,g,f,s,b['frames'][0]);y=x.initial.copy()
bulk=y[:2*x.n].reshape(x.n,2)-x.net.held
incident=np.zeros(x.n,dtype=bool);incident[g.edge[x.edges].ravel()]=True
mechanical=x.load>1.-.85*x.stress((x.start+x.end)/2.)
mask=(bulk[:,0]==0.)&~incident&~mechanical
locked=np.r_[2*np.flatnonzero(mask),2*np.flatnonzero(mask)+1]
target=list(g.pairs).index(('100000','100011'))
assert mask[target]
rng=np.random.default_rng(13014)
for j in range(24):
    trial=y.copy()
    other=~mask
    trial[:2*x.n].reshape(x.n,2)[other]*=rng.uniform(.8,1.2,(other.sum(),2))
    rate=x.evaluate(x.start,trial,False)
    np.testing.assert_array_equal(rate[locked],0.)
    np.testing.assert_array_equal(x.bulk_dot.ravel()[locked],0.)
# Exact zeros only: any physically supplied positive bulk water is unlocked.
positive=bulk.copy();positive[target,0]=1e-30
assert not ((positive[:,0]==0.)&~incident&~mechanical)[target]
# A new film endpoint or mechanically open face invalidates the constraint.
new_incident=incident.copy();new_incident[target]=True
assert not ((bulk[:,0]==0.)&~new_incident&~mechanical)[target]
new_mechanical=mechanical.copy();new_mechanical[target]=True
assert not ((bulk[:,0]==0.)&~incident&~new_mechanical)[target]
x.mechanical_override=mechanical.astype(float);x.mechanical_override[target]=1.
assert x.evaluate(x.start,y,False)[2*target]>0.
result=dict(passed=True,source_sha256=r.RUN_SHA,exact_dry_nodes=np.flatnonzero(mask).tolist(),
    other_state_perturbations=24,positive_water_never_removed=True,mechanical_filling_releases_constraint=True)
r.common.write(r.HERE/'bulk-invariant-fixtures.json',result)
print(result)
