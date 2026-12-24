"""POST HOC. Do contrast-axis exits have the other marker low? End positions, and the same for NG-2 and for the circuit."""
import json,numpy as np
from benchmarks.stage_response import calibrated_formation_check as F
b=json.loads((F.OUTROOT/'calibrated-formation-check-v1/branches.json').read_text()); pos,_=F.circuit_positions()
tot=np.zeros(3)
for u in F.MOVIES:
    rows=[x for x in b if x['unit']==u]; P=np.array([x['position'] for x in rows],float); w=np.array([x['weight'] for x in rows])
    a,e=P[:,:3].mean(1),P[:,14:].mean(1); d0,d1=a[:,0]-a[:,1],e[:,0]-e[:,1]; un=abs(d0)<.5; N,G=un&(d1>=.5),un&(d1<=-.5)
    q=lambda m:w[m].sum()
    print(u,'exit weight N %.2f, of which GATA6<=0.4: %.2f, GATA6>=0.6: %.2f | G %.2f, of which NANOG<=0.4: %.2f, NANOG>=0.6: %.2f'%(q(N),q(N&(e[:,1]<=.4)),q(N&(e[:,1]>=.6)),q(G),q(G&(e[:,0]<=.4)),q(G&(e[:,0]>=.6))),
          '| all cells both>=0.6: entry %.2f end %.2f | end s mean %.2f (resolved = 1, circuit 1.2), entry s %.2f'%(q((a>=.6).all(1))/w.sum(),q((e>=.6).all(1))/w.sum(),w@e.sum(1)/w.sum(),w@a.sum(1)/w.sum()),
          '| change N %.2f G %.2f'%tuple(w@(e-a)/w.sum()))
    tot+=[q(N|G),q(N&(e[:,1]<=.4))+q(G&(e[:,0]<=.4)),q(N&(e[:,1]>=.6))+q(G&(e[:,0]>=.6))] if u in F.TEST else 0
print('test embryos: exits %.2f, other marker low %.2f, other marker high %.2f'%tuple(tot))
for ai,age in enumerate(F.AGES):
    p=pos[0,ai,0]; e=p[14:17].mean(0).reshape(-1,2); print('circuit age',age,'both>=0.6 at end %.2f, end s %.2f'%((e>=.6).all(1).mean(),e.sum(1).mean()))
# spread at 16 h in raw units versus NG-2 terminal classes: where are the test embryos' cells relative to NG-2's highest values
for u in F.MOVIES:
    rows=[x for x in b if x['unit']==u]; X=np.array([x['raw'] for x in rows],float)[:,14:].mean(1); print(u,'hour 14-16 raw NANOG %s | GATA6 %s'%(np.quantile(X[:,0],[0,.5,1]).round(0),np.quantile(X[:,1],[0,.5,1]).round(0)))
