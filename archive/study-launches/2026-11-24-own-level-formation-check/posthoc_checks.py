"""POST HOC, after the registered run was scored. Nothing here changes a registered outcome."""
import numpy as np
from benchmarks.stage_response import own_level_formation_check as O, calibrated_formation_check as C
d=O.prepare(); circ,_=O.load_circuit(); rng=np.random.default_rng(0)
from scipy.stats import spearmanr
print('1. Part A: terminal rank correlation, leave-one-cell-out, and how far each ratio is from 0.5 (nominal floor)')
for u in O.LEVELS:
    X,n=O.terminal_readings(d['term'][u]); k=n>0; x=X[k]-d['floor'][u]; se=d['jitter'][u]/np.sqrt(np.median(n[k])); r=O.levels(x,se)
    loo=[O.levels(np.delete(x,i,0),se) for i in range(len(x))]
    boot=[O.levels(x[rng.integers(0,len(x),len(x))],se)['passes'] for _ in range(2000)]
    print(u,'rho %.2f'%spearmanr(x[:,0],x[:,1])[0],'n',len(x),'ratios',np.round(r['ratio'],3),'gap',np.round(r['gap'],1),'LOO passes %d/%d'%(sum(q['passes'] for q in loo),len(x)),'bootstrap passes %.2f'%np.mean(boot),
          'levels low',r['low'].round(0),'high',r['high'].round(0),'frac both >= .5 of own high',((x/r['high'])>=.5).all(1).mean().round(2))
print('   same rule at each hour from entry (ICM nuclei, single frames, nominal floor)')
for u in O.LEVELS:
    m=d['term'][u]; ok=np.isfinite(m['markers']).all(1); first=None
    ent=d['movies'][u]['entry'] if u in d['movies'] else None
    out=[]
    for fr in sorted(set(m['frames'].tolist())):
        k=np.flatnonzero((m['frames']==fr)&m['icm']&ok)
        if len(k)<12 or (ent is not None and (fr-ent)%8): continue
        if ent is None and (fr%8): continue
        r=O.levels(m['markers'][k]-d['floor'][u],d['jitter'][u]); out.append((('%+dh'%((fr-ent)//4)) if ent is not None else 'f%d'%fr,len(k),bool(r['passes']),r.get('ratio',np.array([np.nan,np.nan])).round(2).tolist()))
    print(u,out)
print('2. 3x3 table of eligible weight, nominal (rows NANOG down/hold/up, columns GATA6 down/hold/up); and mean log fold')
for u in O.MOVIES:
    t=d['tracks'][u]; a,na=O.mean_window(t['X'],C.ENTRY); b,nb=O.mean_window(t['X'],C.END); a-=d['floor'][u]; b-=d['floor'][u]; j=d['jitter'][u]
    e=(a>=3*j/np.sqrt(na)[:,None]).all(1); r=np.maximum(b,j/np.sqrt(nb)[:,None])/a; c=lambda v:np.where(v>=1.5,2,np.where(v<=1/1.5,0,1)); T=np.zeros((3,3))
    for k in np.flatnonzero(e): T[c(r[k,0]),c(r[k,1])]+=t['w'][k]
    L=np.log(r[e]); w=t['w'][e]; q=w.sum(); m=(w[:,None]*L).sum(0)/q
    print(u,'eligible %.1f'%q,np.round(T/q,2).tolist(),'mean log fold N %.2f G %.2f -> x%.2f x%.2f'%(*m,*np.exp(m)),'corr of log folds %.2f'%(lambda q:q[0,1]/np.sqrt(q[0,0]*q[1,1]))(np.cov(L.T,aweights=w)))
p=circ[0,0,0]; e=p[:3].mean(0).reshape(-1,2); b=p[14:].mean(0).reshape(-1,2); k=(e/C.MODEL_HIGH>=.25).all(1); L=np.log(b[k]/e[k]); print('circuit age 10: corr of log folds %.2f, n %d'%(np.corrcoef(L.T)[0,1],k.sum()))
print('3. NG-7 entry positions on its own (failed) levels, and NG-5 on its own (failed) levels: reported for reading only')
for u in O.TEST:
    X,n=O.terminal_readings(d['term'][u]); k=n>0; r=O.levels(X[k]-d['floor'][u],d['jitter'][u]/np.sqrt(np.median(n[k])))
    f,pos=O.coexpressing_weight(d['tracks'][u]['X'],d['tracks'][u]['w'],d['floor'][u],r['low'],r['high']); print(u,'weight with both >= .25: %.2f'%f,'median position N,G',np.median(pos,0).round(2))
print('4. B4 in each embryo at each setting, dropping one founder at a time (robust to one founder?)')
for s,f in O.settings():
    row=[]
    for u in O.TEST:
        t=d['tracks'][u]; full=O.fold_summary(t['X'],t['w'],d['floor'][u]+s,d['jitter'][u],f)['riseG']
        loo=[O.fold_summary(t['X'][:,t['owner']!=o],t['w'][t['owner']!=o],d['floor'][u]+s,d['jitter'][u],f)['riseG'] for o in set(t['owner'].tolist())]; row.append('%s %.2f (%.2f-%.2f)'%(u,full,min(loo),max(loo)))
    print(O.setting_key(s,f),row)
print('5. ICM vs other founders co-rise at every setting (B5 was nominal only)')
for s,f in O.settings():
    print(O.setting_key(s,f),{u:(round(O.fold_summary(d['tracks'][u]['X'],d['tracks'][u]['w'],d['floor'][u]+s,d['jitter'][u],f)['corise'],2),round(O.fold_summary(d['others'][u]['X'],d['others'][u]['w'],d['floor'][u]+s,d['jitter'][u],f)['corise'],2)) for u in O.TEST})
