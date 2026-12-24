"""Check the resistor solve independently at the failing Newton probe."""
import numpy as np
import mpmath as mp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
import run as r
mp.mp.dps=100
b,m,geo,f,s,g=r.setup(r.HERE/'restart-44.5.pkl');x=r.System(m,g,f,s,b['frames'][0])
rows=[]
for amount in (0.,1e-16,1e-14,1e-12):
 y=x.initial.copy();y[2*x.n+16]=amount
 x.evaluate(44.5,y,False)
 net=x.net;free=np.maximum(0.,y[:2*x.n:2]-net.held[:,0]);e=x.edges;h=net.bank[e,0]/net.cross_area[e]
 C=h**3/net.inverse_mobility[e];ends=g.edge[e];k=net.port_reference*r.law.wetness(free,net.v0);pi=x.gamma*r.law.head(free,net.v0)
 p,B,_,_=r.law.port_network(x.n,ends,C,k,pi)
 used=C>0;adj=coo_matrix((np.ones(used.sum()),(ends[used,0],ends[used,1])),shape=(x.n,x.n));_,lab=connected_components(adj+adj.T)
 errors=[]
 for label in np.unique(lab[ends[used].ravel()]):
  nodes=np.flatnonzero(lab==label)
  if not np.any(k[nodes]>0):continue
  index={int(v):i for i,v in enumerate(nodes)};A=mp.matrix(len(nodes));rhs=mp.matrix(len(nodes),1)
  for i,v in enumerate(nodes):A[i,i]=mp.mpf(float(k[v]));rhs[i]=mp.mpf(float(k[v]))*mp.mpf(float(pi[v]))
  for (a,bb),c in zip(ends[used],C[used]):
   if int(a) not in index:continue
   i,j=index[int(a)],index[int(bb)];v=mp.mpf(float(c));A[i,i]+=v;A[j,j]+=v;A[i,j]-=v;A[j,i]-=v
  exact=np.array(list(mp.lu_solve(A,rhs)),float)
  err=abs(exact-p[nodes]).max()
  errors.append(dict(nodes=nodes.tolist(),maximum_pressure_error=float(err),row_sum_error=float(abs(B[np.ix_(nodes,nodes)].sum(axis=1)-1.).max()),
    pressure=p[nodes].tolist(),reference=exact.tolist(),ports=k[nodes].tolist()))
 rows.append(dict(probe=amount,components=errors))
r.common.write(r.HERE/'pressure-probe.json',rows)
for row in rows:print(row['probe'],[(z['maximum_pressure_error'],z['row_sum_error']) for z in row['components']])
