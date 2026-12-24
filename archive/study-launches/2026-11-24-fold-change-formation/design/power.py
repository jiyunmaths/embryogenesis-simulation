"""Design stage. Entry eligibility under each floor (entry readings only), terminal-track availability (counts only), and detection by beta-binomial embryos."""
import numpy as np
from benchmarks.stage_response import calibrated_formation_check as C
for u in ('NG-5','NG-7'):
    m=C.load_movie(u); ok=np.isfinite(m['markers']).all(1); fl=np.quantile(m['markers'][ok],.05,axis=0); se=C.jitter(m)/np.sqrt(3)
    for nm,sel in (('ICM founders',m['usable']&m['icm']),('other founders',m['usable']&~m['icm'])):
        t=C.branches(m,np.flatnonzero(sel)); a=np.nanmean(t['X'][:3],0)-fl; end=np.isfinite(t['X'][14:]).all(-1).sum(0)>=2
        print(u,nm,'n',int(sel.sum()),'eligible weight by floor',{d:float(round(t['w'][((a-d)>=3*se).all(1)].sum(),1)) for d in (-4,0,4)},'with 2+ end readings',round(float(t['w'][end].sum()),1))
    last=(m['frames']>=m['frames'].max()-7); print('  terminal ICM',len(m['terminal']),'ICM joint readings in last 2 h',int((last&ok&m['icm']).sum()))
# NG-4: last two hours only (frames 153-160, outside the flagged interval 75-125); counts only
import json
with np.load(C.OBS/'NG-4-observations.npz') as z:
    f=z['frame']; g=np.isfinite(z['Nanog'])&np.isfinite(z['Gata6'])&~z['quality']; ids,_=C.annotation('NG-4_graph_signal_t1_t160.npz'); t=np.isin(z['Name'],ids)
    print('NG-4 terminal ICM',int(t.sum()),'joint unflagged',int((t&g).sum()),'frames with readings in last 8',sorted(set(f[(f>=153)&g].tolist())))
rng=np.random.default_rng(0)
def det(p,limit,n=(10,9),icc=.1,R=20000):
    v=0
    for k in n:
        q=np.full(R,p) if p in (0,1) else rng.beta(p*(1/icc-1),(1-p)*(1/icc-1),R); v=v+rng.binomial(k,q)/k
    return np.mean(v/2>limit)
for nm,l in (('co-rise, line .25',.25),('loss toward G factor 1.5 limit .24',.24),('loss toward N .32',.32),('GATA6-only rise .25',.25)):
    print(nm,{p:round(float(det(p,l)),2) for p in (.1,.2,.3,.4,.5,.6)})
