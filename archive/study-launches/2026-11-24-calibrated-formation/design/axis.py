"""Design stage: contrast axis d = p_N - p_G. NG-2 terminal labels (calibration) and circuit (already seen). No movie formation scores."""
import io,contextlib,sys,numpy as np
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()): import power as W
C=W.C
for k,a in W.rules.items():
    p=(W.x-a[[0,2]])/(a[[1,3]]-a[[0,2]]); d=p[:,0]-p[:,1]
    print('NG-2',k,'d EPI',np.sort(d[W.l=='E']).round(2),'PE',np.sort(d[W.l=='PE']).round(2),'DP',d[W.l=='DP'].round(2),{t:((d[W.l=='E']>=t).sum(),(d[W.l=='PE']<=-t).sum()) for t in (.4,.5,.6)})
def sim(age,half,t,n=2000,seed=3,noise=True):
    ai,hi_=(10,50).index(age),(2.3,.5,6.).index(half); rng=np.random.default_rng(seed); o=[]
    for _ in range(n):
        row=[]
        for j,(sn,sg,m) in zip(rng.choice(24,3,replace=False),C.NOISE.values()):
            p=C.pos[0,ai,hi_][:,j,rng.choice(16,m,replace=False)]+noise*rng.normal(size=(17,m,2))*[sn,sg]; d=p[...,0]-p[...,1]; un=abs(d[0])<t; nu=max(un.sum(),1)
            row.append((un.mean(),((d[14:17]>=t).all(0)&un).sum()/nu,((d[14:17]<=-t).all(0)&un).sum()/nu,d[0].mean(),p[0].sum(1).mean(),(d[0]>=t).mean(),(d[0]<=-t).mean(),abs(d[14:17].mean(0)-d[0]).mean(),d[14:17].mean(0).std()))
        o.append(np.mean(row,0))
    q=np.quantile(o,[.025,.5,.975],axis=0); return {n:'%.2f (%.2f, %.2f)'%(q[1,i],q[0,i],q[2,i]) for i,n in enumerate(('unres','exitN','exitG','d0','sum0','N0','G0','move','spread16'))}
for t in (.5,.6):
    for age in (10,50):
        for half in (2.3,.5,6.): print('line',t,'age',age,'half',half,sim(age,half,t))
