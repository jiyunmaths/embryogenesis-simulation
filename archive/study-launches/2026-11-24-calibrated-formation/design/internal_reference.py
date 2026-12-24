"""Design stage: can terminal non-ICM nuclei or the terminal ICM distribution act as internal references? Anchors only, no formation score."""
import io,contextlib,numpy as np,sys
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()): import anchors as A
for u,r in A.R.items():
    spec,nm,fr,ch,mk,fl,icm=r['m']; T=fr.max(); ok=np.isfinite(mk).all(1)&~fl; ids=set(r['ids'])
    last=[t for t in range(T,T-9,-1) if ((fr==t)&ok).sum()>20][0]
    isI=np.array([n in ids for n in nm]); t=(fr==T); print(u,'terminal frame',T,'joint readings there',(t&ok).sum(),'ICM',(t&ok&isI).sum())
    if not (t&ok).sum(): continue
    for j,c in enumerate(('NANOG','GATA6')):
        i,o=np.sort(mk[t&ok&isI,j]),mk[t&ok&~isI,j]
        print('  %s ICM sorted %s\n     non-ICM n %d q10/50/90 %.0f %.0f %.0f'%(c,' '.join('%.0f'%v for v in i),len(o),*np.quantile(o,[.1,.5,.9])))
    # whole-embryo drift of the low end: q10 of all nuclei by hour from entry
    row=[]
    for h in range(0,(T-r['ent'])//4+1,4):
        w=(fr==r['ent']+4*h)&ok
        if w.sum()>8: row.append((h,)+tuple(np.round(np.quantile(mk[w],.1,axis=0),0))+tuple(np.round(np.quantile(mk[w],.5,axis=0),0)))
    print('  hour: q10 N,G  median N,G',[tuple(int(v) for v in x) for x in row])
