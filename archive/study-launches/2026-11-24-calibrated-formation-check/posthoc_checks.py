"""POST HOC, written after the outcomes. Per-embryo contrasts, channel changes, clocks, matched time after division and dependence on one founder."""
import json,numpy as np
from benchmarks.stage_response import calibrated_formation_check as F
O=F.OUTROOT/'calibrated-formation-check-v1'; r=json.loads((O/'result.json').read_text()); b=json.loads((O/'branches.json').read_text())
pos,_=F.circuit_positions(); anchors={k:np.array(v) if isinstance(v,list) else v for k,v in r['anchors'].items()}; jit={u:np.array(v) for u,v in r['jitter'].items()}; sd=F.noise_sd(jit,anchors)
for i,u in enumerate(F.TEST):
    for age in F.AGES:
        o=F.reference(pos,[sd[i]],[(11,9)[i]],age,2.3); q=np.quantile(o,[.025,.975],axis=0); print(u,'single-preparation circuit age',age,{k:'%.2f-%.2f'%(q[0,F.NAMES.index(k)],q[1,F.NAMES.index(k)]) for k in ('sum0','move','exit','exitG')})
    print(u,'movement by gain',{g:round(v['embryos'][u]['move'],3) for g,v in r['grid'].items()})
    rows=[x for x in b if x['unit']==u]; P=np.array([x['position'] for x in rows],float); w=np.array([x['weight'] for x in rows]); fo=np.array([x['founder'] for x in rows])
    a,e=P[:,:3].mean(1),P[:,14:].mean(1); print(u,'weighted mean position entry N,G',(w@a/w.sum()).round(2),'end',(w@e/w.sum()).round(2),'| founders',len(set(fo)))
    d0,d1=a[:,0]-a[:,1],e[:,0]-e[:,1]
    for f in sorted(set(fo)): m=fo==f; print('    ',f,'branches',m.sum(),'entry d %.2f s %.2f'%(d0[m][0],a[m][0].sum()),'end d',d1[m].round(2),'end s',e[m].sum(1).round(2))
    loo=[]
    for f in set(fo): m=fo!=f; s=F.summary(P[m].transpose(1,0,2),w[m]); loo.append((s['move'],s['exit']))
    print('    leave-one-founder-out movement %.2f-%.2f exit %.2f-%.2f'%(*np.array(loo)[:,0][[np.argmin(np.array(loo)[:,0]),np.argmax(np.array(loo)[:,0])]],*np.array(loo)[:,1][[np.argmin(np.array(loo)[:,1]),np.argmax(np.array(loo)[:,1])]]))
for half in (.5,2.3,6.):
    up={a:np.quantile(F.reference(pos,sd,[11,9],a,half)[:,F.NAMES.index('move')],.975) for a in F.AGES}; print('clock',half,'movement limit %.2f'%max(up.values()),'movies nominal %.2f, lowest gain %.2f'%(r['grid']['N1_G1']['mean']['move'],min(v['mean']['move'] for v in r['grid'].values())))
