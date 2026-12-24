"""Centered full-rate directional check of the implicit Newton Jacobian."""
import numpy as np
import run as r
b,m,geo,f,s,g=r.setup()
x=r.System(m,g,f,s,b['frames'][0]);y=x.initial.copy()
jac=x.jacobian(43.,y)
direction=np.random.default_rng(1314).normal(size=len(y))*abs(y)
direction[x.ledger_start:]=0.
epsilon=1e-6
finite=(x.evaluate(43.,y+epsilon*direction)-x.evaluate(43.,y-epsilon*direction))/(2*epsilon)
linear=jac@direction
rows=[]
for name,a,z in (('owned_films',0,x.core),('lifts',x.core,x.ledger_start),('ledgers',x.ledger_start,x.size)):
    error=float(abs(finite[a:z]-linear[a:z]).max())
    rows.append(dict(block=name,absolute=error,relative=error/max(1e-10,float(abs(finite[a:z]).max()))))
np.testing.assert_allclose(linear,finite,atol=2e-5,rtol=2e-4)
r.common.write(r.HERE/'jacobian-fixture.json',dict(passed=True,blocks=rows))
print(rows)
