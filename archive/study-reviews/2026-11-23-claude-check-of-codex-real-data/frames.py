"""Duration against every one of the 13 single frames and against random k-frame averages, Codex's own fit and folds. Post hoc."""
import sys; sys.path.insert(0,'.')
import numpy as np
from benchmarks.stage_response import sustained_erk_gata6 as S
cells,_,_=S.read_tracks(S.DATA/'Lineage_2hr.csv')
def loss(pos,neg,feat):
    rows=[r for r in cells if r['truth'] in pos|neg]; ids,g,c=np.unique([r['embryo'] for r in rows],return_inverse=True,return_counts=True)
    st=np.array([S.STAGES.index(r['stage']) for r in rows]); y=np.array([int(r['truth'] in pos) for r in rows]); w=1/c[g]; x=np.array([feat(r) for r in rows],float).reshape(len(rows),-1); out=[]
    for j in range(len(ids)):
        t=g==j; p=S.forecast(st,x,y,w,~t); out.append(-np.where(y[t],np.log(p),np.log1p(-p)).mean())
    return np.array(out)
dur=lambda r:[r['duration']]; rng=np.random.default_rng(7)
for ep,(pos,neg) in S.ENDPOINTS.items():
    d=loss(pos,neg,dur); L=[loss(pos,neg,lambda r,j=j:[r['ranks'][j]]) for j in range(13)]
    i=rng.integers(len(d),size=(10000,len(d)))
    print(ep,'duration %.4f'%d.mean(),'single frames',[round(l.mean(),4) for l in L],'mean %.4f'%np.mean(L),'worst frame index',int(np.argmax([l.mean() for l in L])))
    g=np.mean(L,0)-d; print('  duration minus average single frame: gain %.4f [%.4f %.4f]'%(g.mean(),*np.quantile(g[i].mean(1),[.025,.975])),' frames with gain CI>0:',sum(np.quantile((l-d)[i].mean(1),.025)>0 for l in L))
    print('  gain vs frames 5..60 only %.4f'%(np.mean(L[1:],0)-d).mean())
