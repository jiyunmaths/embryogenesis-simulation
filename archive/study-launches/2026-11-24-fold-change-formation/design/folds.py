"""Design stage. Part B: circuit limits, planted power, and NG-2. No NG-5/7 change is computed."""
import numpy as np
from benchmarks.stage_response import calibrated_formation_check as C
from rules import exists
NAMES=('corise','lossG_to_N','lossN_to_G','gataonly','eligible')
def classes(a,b,se,f):
    """a,b entry/end means above floor (cell,2); se 3-reading SE. Eligible: both entry markers >= 3 se."""
    e=(a>=3*se).all(1); r=np.maximum(b,se)/np.maximum(a,se); up,dn=r>=f,r<=1/f
    return e,dict(corise=up.all(1),lossG_to_N=dn[:,1]&~dn[:,0],lossN_to_G=dn[:,0]&~dn[:,1],gataonly=up[:,1]&~up[:,0])
def score(a,b,se,f,w=None):
    e,c=classes(a,b,se,f); w=np.ones(len(a)) if w is None else w; q=w[e].sum()
    return [float((w*(e&c[k])).sum()/q) if q else 0. for k in NAMES[:4]]+[float(q)]
def ref(pos,rel,founders,f,draws,seed):
    rng=np.random.default_rng(seed); out=[]
    for _ in range(draws):
        r=[]
        for k,sd,m in zip(rng.choice(pos.shape[1],2,replace=False),rel,founders):
            p=pos[:,k][:,rng.choice(pos.shape[2],m,replace=False)]; mu=pos[:3,k].mean((0,1)); s=sd*mu
            p=p+rng.normal(size=p.shape)*s; r.append(score(p[:3].mean(0),p[14:].mean(0),s/np.sqrt(3),f))
        out.append(np.mean(r,0))
    return np.array(out)
if __name__=='__main__':
    with np.load(C.CIRCUIT) as z: A=z['markers'][0]
    MEAN={'NG-5':(41.,16.),'NG-7':(39.,17.)}; J={'NG-5':(6.47,3.26),'NG-7':(4.72,3.14)}       # rounded entry means, see feasibility.txt
    rel=[np.array(J[u])/np.array(MEAN[u]) for u in J]; print('relative noise per reading',[r.round(2) for r in rel])
    for f in (1.5,2.):
        lim=[]
        for ai,age in enumerate(C.AGES):
            o=ref(A[ai,0],rel,(11,9),f,3000,[7,age]); q=np.quantile(o,[.025,.5,.975],axis=0); lim.append(q[2])
            print('factor',f,'age',age,' '.join('%s %.2f (%.2f-%.2f)'%(n,q[1,i],q[0,i],q[2,i]) for i,n in enumerate(NAMES)))
        print('   stricter upper limits',dict(zip(NAMES[:4],np.max(lim,0)[:4].round(2))))
    # stationary cells with that noise, and with slow drift in gain common to both channels
    rng=np.random.default_rng(1)
    for f in (1.5,2.):
        for drift in (1.,1.25,1.5):
            v=[]
            for _ in range(1500):
                s=[]
                for m,sd in zip((11,9),rel):
                    x=np.tile([1.,1.],(m,1)); se=sd/np.sqrt(3); s.append(score(x+rng.normal(size=x.shape)*se,drift*x+rng.normal(size=x.shape)*se,se,f)[0])
                v.append(np.mean(s))
            print('factor',f,'common gain drift',drift,'apparent co-rise median %.2f, 97.5%% %.2f'%(np.median(v),np.quantile(v,.975)))
    # NG-2
    m=C.load_movie('NG-2'); x=m['markers']; ok=np.isfinite(x).all(1); fl=np.quantile(x[ok],.05,axis=0); j=C.jitter(m)
    t=C.branches(m,np.flatnonzero(m['usable']&m['icm'])); X=t['X']
    for df in (-4,0,4):
        for f in (1.5,2.): print('NG-2 floor %+d factor %g'%(df,f),dict(zip(NAMES,np.round(score(np.nanmean(X[:3],0)-fl-df,np.nanmean(X[14:],0)-fl-df,j/np.sqrt(3),f,t['w']),2))))
    ICM=m['icm']
    for h in (0,4,8,12,16,20,24,26):
        fr=m['entry']+4*h; c=np.flatnonzero((abs(m['frames']-fr)<=2)&ICM&ok); k=np.flatnonzero((m['frames']==fr)&ICM&ok)
        if len(k)<6: continue
        r,o=exists(x[k]-fl,j/np.sqrt(1)); print('NG-2 rule at entry + %d h: n %d'%(h,len(k)),r,{a:np.round(b,2) for a,b in o.items()})
    lo,hi=np.array([16.7,9.4]),np.array([66.1,33.]); a=np.nanmean(X[:3],0)-fl; p=(a-lo)/(hi-lo); print('NG-2 entry positions on its own labels: G max %.2f median %.2f | N median %.2f'%(p[:,1].max(),np.median(p[:,1]),np.median(p[:,0])))
