"""Design stage: reading noise per channel in units of an internal scale, and within-embryo ICM spread at the terminal frame. No class calls."""
import io,contextlib,sys,numpy as np
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()): import anchors as A
for u,r in A.R.items():
    spec,nm,fr,ch,mk,fl,icm=r['m']; s=spec['stride']; ix={n:i for i,n in enumerate(nm)}; T=fr.max()
    d={0:[],1:[]}
    for i in np.flatnonzero(icm&(fr%s==0)):
        p=[i]
        while len(ch[p[-1]])==1 and len(p)<2*s+1: p.append(ch[p[-1]][0])
        if len(p)==2*s+1 and not fl[p].any():
            x=mk[[p[0],p[s],p[2*s]]]
            if np.isfinite(x).all():
                for j in (0,1): d[j].append((x[2,j]-2*x[1,j]+x[0,j])/np.sqrt(6))
    I=np.array([ix[n] for n in r['ids']]); I=I[np.isfinite(mk[I]).all(1)]; nonI=np.setdiff1d(np.flatnonzero((fr==T)&np.isfinite(mk).all(1)),I)
    for j,c in enumerate(('NANOG','GATA6')):
        sd=1.4826*np.median(abs(np.array(d[j]))); q=np.quantile(mk[I,j],[.1,.9]); print(u,c,'n',len(d[j]),'jitter SD %.2f | terminal ICM q10-q90 %.0f-%.0f, jitter/range %.2f | nonICM median %.0f'%(sd,*q,sd/(q[1]-q[0]),np.median(mk[nonI,j])))
    e=r['base']; print('   entry, ICM-subtree founders',(e&icm).sum())
