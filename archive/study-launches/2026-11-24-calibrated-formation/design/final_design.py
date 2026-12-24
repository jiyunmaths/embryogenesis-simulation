"""Design stage: circuit predictions for the final design (two test embryos, NG-2-labelled raw anchors, 3-reading means, d axis), the self-anchored null,
gain-error robustness and power. Circuit only; no movie entry or endpoint position per founder is computed."""
import io,contextlib,sys,numpy as np
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()): import circuit as C
N2=((6.47/49.4,3.26/23.6,11),(4.72/49.4,3.14/23.6,9)); T=.5
def stats(p,t=T):   # p: 17 x cells x (N,G)
    d=p[...,0]-p[...,1]; a,b=d[:3].mean(0),d[14:17].mean(0); un=abs(a)<t; nu=max(un.sum(),1)
    return (p[:3].mean(0).sum(-1).mean(),a.mean(),un.sum(),((b>=t)&un).sum()/nu,((b<=-t)&un).sum()/nu,((abs(b)>=t)&un).sum()/nu,abs(b-a).mean(),b.std())
NAMES=('sum0','d0','unres','exitN','exitG','exit','move','spread')
def sim(age,half,n=4000,seed=5,self_anchor=False,lev=0,tf=None):
    ai,hi=(10,50).index(age),(2.3,.5,6.).index(half); rng=np.random.default_rng([seed,age,hi]); o=[]
    for _ in range(n):
        r=[]
        for j,(sn,sg,m) in zip(rng.choice(24,2,replace=False),N2):
            p=C.pos[lev,ai,hi][:,j]+rng.normal(size=(17,16,2))*[sn,sg]
            if self_anchor: lo,hh=np.quantile(p[16],[.1,.9],axis=0); p=(p-lo)/(hh-lo)
            if tf is not None: p=p*tf
            r.append(stats(p[:,rng.choice(16,m,replace=False)]))
        o.append(np.mean(r,0))
    return np.array(o)
Q=lambda o:{k:'%.2f (%.2f, %.2f)'%(m,l,h) for k,l,m,h in zip(NAMES,*np.quantile(o,[.025,.5,.975],axis=0))}
if __name__=='__main__':
    for age in (10,50):
        for half in (2.3,.5,6.): print('absolute age',age,'half',half,Q(sim(age,half)))
        print('absolute age',age,'coarse step',Q(sim(age,2.3,lev=1)))
        print('SELF-ANCHORED age',age,'half 2.3',Q(sim(age,2.3,self_anchor=True)))
    # false positive and power: score the circuit against its own interval under gain errors; planted exits and planted sums
    up=max(np.quantile(sim(a,2.3)[:,5],.975) for a in (10,50)); um=max(np.quantile(sim(a,2.3)[:,6],.975) for a in (10,50)); lo=min(np.quantile(sim(a,2.3)[:,0],.025) for a in (10,50))
    print('limits: exit upper %.2f, move upper %.2f, sum lower %.2f'%(up,um,lo)); rng=np.random.default_rng(9)
    for g in (.8,1.,1.25):
        o=np.concatenate([sim(a,2.3,n=1500,seed=11,tf=np.array([g,g])) for a in (10,50)]); print('gain error x%.2f in both channels: circuit above exit upper %.2f, above move upper %.2f, below sum lower %.2f'%(g,(o[:,5]>up).mean(),(o[:,6]>um).mean(),(o[:,0]<lo).mean()))
    for un in ((11,9),(7,6),(4,3)):
        print('unresolved founders',un,{r:round(float(np.mean([np.mean([rng.binomial(m,rng.beta(r*9,(1-r)*9))/m for m in un])>up for _ in range(4000)])),2) for r in (.1,.2,.3,.4,.5,.7)})
