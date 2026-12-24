"""Design stage only: which development movies carry terminal EPI/PE annotations, and how well do within-movie anchors separate?
Prints anchors, noise and entry positions. No formation, exit or persistence score is computed."""
import re, numpy as np
from collections import Counter
from benchmarks.stage_response.double_positive_formation import movie_inputs, MOVIES
src=(MOVIES/'live-reporter-qualification-v1/source/data/load_dataset.m').read_text()
R={}
for u,(spec,nm,fr,ch,mk,fl,icm) in movie_inputs():
    chunk=src.split("Tree = load('"+spec['file'].replace('.csv','.mat').replace('.npz','.mat')+"');")
    if len(chunk)!=2:
        from pathlib import Path
        chunk=src.split("Tree = load('"+Path(spec['file']).with_suffix('.mat').name+"');")
    if len(chunk)!=2: print(u,'ambiguous',len(chunk)); continue
    c=chunk[1].split('Tree = load(')[0]
    get=lambda k:(lambda m:re.findall(r"'([^']+)'",m.group(1)) if m else [])(re.search(r'Tree\.'+k+r'\s*=\s*\{(.*?)\};',c,re.S))
    ids,lab=get('final_ICM_names'),get('final_ICM_fates'); ix={n:i for i,n in enumerate(nm)}
    print('\n',u,spec['file'],'stride',spec['stride'],'frames',fr.min(),fr.max(),'final ICM',len(ids),Counter(lab),'flag any',fl.any())
    if len(ids)!=len(lab): print('  no fate labels'); 
    cnt=np.bincount(fr); first=int(np.flatnonzero(cnt>=32)[0]); s=spec['stride']; ent=first+(-first)%s; base=(fr==ent)&~fl&np.isfinite(mk).all(1); print('  entry',ent,'n',cnt[ent],'usable',base.sum(),'icm-subtree',(base&icm).sum(),'final n',cnt[fr.max()])
    R[u]=dict(m=(spec,nm,fr,ch,mk,fl,icm),ids=ids,lab=lab,ent=ent,base=base)
    if len(ids)==len(lab) and ids:
        x=np.array([mk[ix[i]] for i in ids]); l=np.array(lab); epi=np.array([v.startswith('EPI') for v in l]); pe=l=='PE'
        for j,c_ in enumerate(('NANOG','GATA6')):
            p,n=(epi,pe) if j==0 else (pe,epi); a,b=np.nanmedian(x[p,j]),np.nanmedian(x[n,j]); e=mk[base,j]
            print('  %s pos med %.1f neg med %.1f ratio %.2f | pos range %.1f-%.1f neg range %.1f-%.1f | entry all med %.1f (q25-75 %.1f-%.1f), entry position median %.2f'%(c_,a,b,a/b,np.nanmin(x[p,j]),np.nanmax(x[p,j]),np.nanmin(x[n,j]),np.nanmax(x[n,j]),np.median(e),*np.quantile(e,[.25,.75]),(np.median(e)-b)/(a-b)))
