"""Independent (pandas) recount of Codex's Simon 2020 ERK-KTR analyses plus post hoc controls. Read-only, outcomes known."""
import numpy as np
from itertools import product
from scipy.special import expit
from scipy.optimize import minimize
D='/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-reporter-precision-v1/'
import csv
from collections import defaultdict
from scipy.stats import rankdata
raw=[r for r in csv.DictReader(open(D+'Lineage_2hr.csv')) if r['Stage'] in ('32_64','64_128')]
BAD={'Mitosis','Apoptosis','Bad Segmentation'}
for r in raw: r['lab']=set(r['Label'].split(';')); r['t']=int(r['TimeM']); r['v']=float(r['Value']); r['k']=(r['Embryo.Id'],r['MtUniqueID'])
T=list(range(0,116,5)); P=defaultdict(dict); ZZ={}
for r in raw:
    if r['TE.ICM']=='ICM' and not r['lab']&BAD and r['v']>0: P[r['k'][0],r['t']][r['k'][1]]=r['v']; ZZ[r['k'],r['t']]=float(r['Z'])
RK={}
for (u,t),x in P.items():
    q=2*(rankdata(list(x.values()))-.5)/len(x)-1
    for k,v in zip(x,q): RK[(u,k),t]=v
end={r['k']:r['Identity'] for r in raw if r['t']==115 and r['TE.ICM']=='ICM' and not r['lab']&(BAD|{'DN'}) and r['Identity'] in ('EPI','DP','PrE')}
ix=sorted(k for k in end if (k,0) in RK); lab=np.array([end[k] for k in ix]); emb=np.array([k[0] for k in ix]); stage={r['Embryo.Id']:r['Stage'] for r in raw}; st=np.array([stage[u] for u in emb])
tab=lambda f:np.array([[f(k,t) for t in T] for k in ix]); R=tab(lambda k,t:RK.get((k,t),np.nan)); V=tab(lambda k,t:P[k[0],t].get(k[1],np.nan)); Z=tab(lambda k,t:ZZ.get((k,t),np.nan))
I=lambda ts:[T.index(t) for t in ts]
print('cells',len(ix),{c:int((lab==c).sum()) for c in set(lab)},'embryos',len(set(emb)),'complete0-60',np.isfinite(R[:,:13]).all(1).sum())
def auc(x,pos,neg,sub=None):
    out=[]
    for u in sorted(set(emb)):
        if sub and stage[u]!=sub: continue
        a=x[(emb==u)&np.isin(lab,pos)]; b=x[(emb==u)&np.isin(lab,neg)]; a,b=a[np.isfinite(a)],b[np.isfinite(b)]
        if len(a) and len(b): df=a[:,None]-b; out.append(((df>0)+.5*(df==0)).mean())
    return np.mean(out),len(out)
W=np.r_[.5,np.ones(11),.5]; H=R[:,:13]
feats={'t0':R[:,0],'t60':R[:,12],'t115':R[:,23],'dur0-60':(H>0)@W*5,'meanrank0-60':H@W/12,'meanrank0-115':np.nanmean(R,1),'meanrank60-115':np.nanmean(R[:,12:],1),
 'dur60-115':np.nanmean(R[:,12:]>0,1),'meanlogvalue0-60':np.log(V[:,:13]).mean(1),'-Z':-Z[:,0]}
for nm,(p,q) in {'anyG':(['PrE','DP'],['EPI']),'PrEvsEPI':(['PrE'],['EPI']),'PrE v rest':(['PrE'],['DP','EPI']),'DPvEPI':(['DP'],['EPI']),'PrEvDP':(['PrE'],['DP'])}.items():
    print(nm,auc(R[:,0],p,q)[1],{k:round(auc(v,p,q)[0],3) for k,v in feats.items()})
    for s in ('32_64','64_128'): print('    ',s,auc(R[:,0],p,q,s)[1],{k:round(auc(feats[k],p,q,s)[0],3) for k in ('t0','t60','dur0-60','meanrank0-60')})
rng=np.random.default_rng(0)
for k in (1,2,3,5,8,13):
    c=[rng.choice(13,k,replace=False) for _ in range(80 if k<13 else 1)]
    print('frames averaged',k,'rank mean',round(np.mean([auc(R[:,i].mean(1),['PrE','DP'],['EPI'])[0] for i in c]),3),'fraction above median',round(np.mean([auc((R[:,i]>0).mean(1),['PrE','DP'],['EPI'])[0] for i in c]),3))
print('single-frame AUC by time',[round(auc(R[:,j],['PrE','DP'],['EPI'])[0],3) for j in range(24)])
rows=[]
for u in sorted(set(emb)):
    for a,b in product(np.flatnonzero((emb==u)&(lab=='PrE')),np.flatnonzero((emb==u)&(lab=='EPI'))):
        s=V[a,:5]-V[b,:5]; rows.append((u,s[0]<0,(s<0).all(),(s>0).all(),np.isfinite(s).all(),s[-1]<0))
q=np.array(rows,dtype=object); U=q[:,0]; rev=q[:,1].astype(bool); ar=q[:,2].astype(bool); af=q[:,3].astype(bool)
print('pairs',len(q),q[:,4].sum(),'rev',rev.sum(),'allrev',ar.sum(),'allfwd',af.sum())
us=sorted(set(U)); g=[ar[(U==u)&rev].mean() for u in us if ((U==u)&rev).any()]; f=[af[(U==u)&~rev].mean() for u in us if ((U==u)&~rev).any()]
print('persist rev %.4f (%d) persist fwd %.4f (%d) t0 order %.4f'%(np.mean(g),len(g),np.mean(f),len(f),1-np.mean([rev[U==u].mean() for u in us])))
print('all five reversed, share of all pairs',np.mean([ar[U==u].mean() for u in us]),'all forward',np.mean([af[U==u].mean() for u in us]))
