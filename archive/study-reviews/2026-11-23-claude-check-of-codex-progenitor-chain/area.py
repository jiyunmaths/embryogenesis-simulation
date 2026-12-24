"""Post hoc: area below the fold vs dwell time, trained on the 230 old tags only, scored on the two fresh cohorts."""
import json,gzip,numpy as np,sys
from benchmarks.stage_response.progenitor_fold_forecast import OLD_TAGS,BASE,LOW
A=sys.argv[1]; rows=[]
for x in map(json.loads,gzip.open(OLD_TAGS,'rt')):
    if x['ligand_source']!='native': continue
    ts,F=[],[]
    for q in sorted((BASE/'progenitor-erk-shuffle-v1'/f"s{x['spread']}-h{x['history']}").glob('t*.npz'),key=lambda q:int(q.stem[1:])):
        z=np.load(q); k=slice(1 if ts else 0,None); ts.append(z['times'][k]); F.append(z['a0_N'][k,-3])
    t,F=np.concatenate(ts),np.concatenate(F); s=x['erk_gain']*F/(2+F); tt=np.arange(0,2601,.05); ss=np.interp(tt,t,s); b=ss<LOW
    e=np.flatnonzero(np.diff(np.r_[0,b.astype(int),0])); dw=max((e[1::2]-e[::2]),default=0)*.05
    ar=max([np.sum(LOW-ss[i:j])*.05 for i,j in zip(e[::2],e[1::2])],default=0.)
    rows.append((dw,ar,x['after_N_loss']=='N',s[-1]<LOW))
R=np.array(rows,float); y=R[:,2]>0; print('train',len(R),y.sum(),'dwell pos min/neg max',R[y,0].min(),R[~y,0].max(),'area',R[y,1].min(),R[~y,1].max())
def best(v):
    u=np.unique(v[v>0]); c=np.r_[(u[1:]+u[:-1])/2]; err=[((v>k)!=y).sum() for k in c]; m=min(err); ks=c[np.array(err)==m]; return ks[len(ks)//2],m
cd,ca=best(R[:,0]),best(R[:,1]); print('train-best dwell cutoff',cd,'area cutoff',ca)
for st in ('fresh-forecast','snapshot-forecast'):
    g=[r for r in json.load(open(f'{A}/{st}.json')) if r['op']=='N']; Y=np.array([r['obs']=='N' for r in g])
    for nm,k,c in (('dwell','dw',cd[0]),('dwell16','dw',16),('area','area',ca[0])):
        v=np.array([r[k] for r in g])>c; print(st,nm,round(float(c),5),'TP',(v&Y).sum(),'FP',(v&~Y).sum(),'FN',(~v&Y).sum())
