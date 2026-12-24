"""Design stage: circuit predictions under calibrated positions, noise matched to each movie. Circuit outcomes only (already seen). No movie scores."""
import numpy as np
z=np.load('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/double-positive-formation-v1/hourly.npz')['markers']
NL,NH,GL,GH=.1042,1.8436,.0037,1.9252
pos=(z-np.array([NL,GL]))/(np.array([NH,GH])-np.array([NL,GL]))   # level,age,half,hour,prep,cell,(N,G)
print('coexpressing state position N %.2f G %.2f'%((1.501-NL)/(NH-NL),(.960-GL)/(GH-GL)))
NOISE={'NG-2':(.035,.046,8),'NG-5':(.10,.14,11),'NG-7':(.07,.09,9)}   # jitter SD / anchor gap, founders
def cls(p,lo,hi):
    n,g=p[...,0],p[...,1]; return np.where((n>=hi)&(g<=lo),1,np.where((g>=hi)&(n<=lo),2,np.where((n>=hi)&(g>=hi),3,np.where((n<=lo)&(g<=lo),4,0))))
for lo,hi in ((.4,.6),(1/3,2/3),(.5,.5)):
  for ai,age in enumerate((10,50)):
    for hi_,half in enumerate((2.3,.5,6.)):
        P=pos[0,ai,hi_]; c=cls(P,lo,hi); e=c[0]; un=(e!=1)&(e!=2); end=c[14:17]
        xn=((end==1).all(0)&un).sum()/un.sum(); xg=((end==2).all(0)&un).sum()/un.sum()
        print('lines %.2f/%.2f age %d half %.1f: entry N-only %.2f G-only %.2f DP %.2f low %.2f between %.2f | unresolved %d -> N %.3f G %.3f | mean pos entry N %.2f G %.2f; end N %.2f G %.2f'%(lo,hi,age,half,*[(e==k).mean() for k in (1,2,3,4,0)],un.sum(),xn,xg,*P[0].mean((0,1)),*P[16].mean((0,1))))
print('noise-matched predictive, three preparations, lines .4/.6')
for ai,age in enumerate((10,50)):
  for hi_,half in enumerate((2.3,.5,6.)):
    rng=np.random.default_rng(20261129+10*ai+hi_); out=[]
    for _ in range(2000):
        k=rng.choice(24,3,replace=False); row=[]
        for j,(sn,sg,m) in zip(k,NOISE.values()):
            cells=rng.choice(16,m,replace=False); p=pos[0,ai,hi_][:,j,cells]+rng.normal(size=(17,m,2))*[sn,sg]; c=cls(p,.4,.6); un=~np.isin(c[0],(1,2))
            a=(c[14:17]==1).all(0)&un; b=(c[14:17]==2).all(0)&un; nu=max(un.sum(),1); row.append((a.sum()/nu,b.sum()/nu,p[0,:,0].mean(),p[0,:,1].mean(),un.sum(),abs(p[16]-p[0]).sum(1).mean()))
        out.append(np.mean(row,0))
    out=np.array(out); q=np.quantile(out,[.025,.5,.975],axis=0)
    print(' age',age,'half',half,{n:'%.2f (%.2f-%.2f)'%(q[1,i],q[0,i],q[2,i]) for i,n in enumerate(('exitN','exitG','pN0','pG0','unresolved','move'))})
