"""Codex's circuit-sustained-erk replay, own ranks and classes, Codex's fit; adds reading noise and per-cell bias to log ERK. Post hoc."""
import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.stats import rankdata
from benchmarks.stage_response import sustained_erk_gata6 as S
z=np.load('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/circuit-sustained-erk-v1/first_hour.npz'); s=z['state'][0,0]; b=z['bounds']
g,n=s[13,...,0]/b[0],s[13,...,1]/b[1]; cls=np.where((n>=.8)&(g<=.1),'N',np.where((g>=.8)&(n<=.1),'G',np.where((g>=.25)&(n>=.25),'C','O')))
print({c:int((cls==c).sum()) for c in 'NGCO'}); W=np.r_[.5,np.ones(11),.5]
def feats(sd,bias,rng):
    L=np.log(s[:13,...,3])+bias*rng.normal(size=(1,24,16))+sd*rng.normal(size=(13,24,16)); R=2*(np.apply_along_axis(rankdata,2,L)-.5)/16-1
    return {'early':R[0],'dur':5*np.tensordot(W,(R>0)*1.,1),'mean':np.tensordot(W,R,1)/12}
def score(x,pos,neg):
    ix=np.argwhere(np.isin(cls,list(pos+neg))); u=ix[:,0]; y=np.array([cls[tuple(i)] in pos for i in ix]).astype(int); X=np.array([x[tuple(i)] for i in ix])[:,None]; ids,gr,c=np.unique(u,return_inverse=True,return_counts=True); w=1/c[gr]; out=[];A=[]
    for j in range(len(ids)):
        t=gr==j; p=S.forecast(np.zeros(len(y),int),X,y,w,~t,n_stages=1); out.append(-np.where(y[t],np.log(p),np.log1p(-p)).mean()); a=S.auc(y[t],p)
        if a is not None: A.append(a)
    return np.array(out),np.mean(A)
for nm,(p,q) in {'any GATA6':('GC','N'),'G v rest':('G','CN'),'G v N':('G','N')}.items():
    for sd,bias in ((0,0),(1.03,2.56),(.06,0),(.2,0),(.5,0),(1,0),(1.5,0),(2.5,0),(1,1),(.5,1.5)):
        e=[];A=[]
        for k in range(1 if sd==0 else 6):
            f=feats(sd,bias,np.random.default_rng(k)); r={a:score(f[a],p,q) for a in f}; e.append([(r['early'][0]-r['dur'][0]).mean(),(r['early'][0]-r['mean'][0]).mean()]); A.append([r[a][1] for a in ('early','dur','mean')])
        e,A=np.mean(e,0),np.mean(A,0); print(f'{nm:10s} frame noise {sd:4} cell bias {bias:4} | gain early->dur {e[0]:+.3f} early->mean {e[1]:+.3f} | AUC early {A[0]:.3f} dur {A[1]:.3f} mean {A[2]:.3f}')
