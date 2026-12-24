"""Target locality, coordinate conservation and the formerly singular dry boundary."""
import numpy as np
import run as r
b,m,geo,f,s,g=r.setup(r.HERE/'restart-44.5.pkl');x=r.System(m,g,f,s,b['frames'][0]);y=x.initial.copy()
F=x.evaluate(44.5,y);bank_dot=F[2*x.n:x.core].reshape(x.mfilm,2)
transformed=x.bulk_dot+r.law.engine.sparse.owners(g.edge[x.edges],bank_dot,x.n)
error=float(abs(transformed-F[:2*x.n].reshape(x.n,2)).max())
assert error<1e-12
x.evaluate(44.5,y,False);bank=x.net.bank.copy()
z=y.copy();z[2*x.n+16]=np.sqrt(np.finfo(float).eps)*1e-6
x.evaluate(44.5,z,False);other=np.ones(len(bank),bool);other[x.edges[8]]=False
np.testing.assert_array_equal(bank[other],x.net.bank[other])
# Trial calls cannot change subsequent physical rates or source accounting.
again=x.evaluate(44.5,y);np.testing.assert_array_equal(F,again)
base=x.evaluate(44.5,y,False)
for i in np.flatnonzero(x.dry):
 probe=y.copy();probe[2*x.n+2*i]=1e-11
 np.testing.assert_array_equal(base,x.evaluate(44.5,probe,False))
r.common.write(r.HERE/'constraint-fixtures.json',dict(passed=True,
 coordinate_rate_error=error,unrelated_banks_unchanged=True,trial_purity=True,
 dry_films=np.flatnonzero(x.dry).tolist(),runner_sha256=r.common.digest(r.HERE/'run.py')))
print('constraint fixtures passed',error)
