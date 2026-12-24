import sys; sys.path.insert(0,'archive/study-reviews/2026-11-23-claude-check-of-codex-real-data')
import io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): import simon as S
L=np.log(S.V); g=[]; sd=[]
for u in S.us:
    P=(S.emb==u)&(S.lab=='PrE'); E=(S.emb==u)&(S.lab=='EPI'); g.append(np.nanmean(L[P,:13])-np.nanmean(L[E,:13]))
    for w in (P,E): 
        x=np.nanmean(L[w,:13],1); sd.append(x.var(ddof=1) if len(x)>1 else np.nan)
d=L[:,1:13]-L[:,:12]; j=np.sqrt(np.nanmean(d**2)/2)
print('mean log C/N gap PrE-EPI %.3f; within-class between-cell SD of 1 h mean %.3f; 5-min frame jitter SD %.3f; jitter/gap %.2f, cell SD/gap %.2f'%(np.mean(g),np.sqrt(np.nanmean(sd)),j,j/np.mean(g),np.sqrt(np.nanmean(sd))/np.mean(g)))
print('model gap 2.06: equivalent jitter %.2f and cell SD %.2f'%(2.06*j/np.mean(g),2.06*np.sqrt(np.nanmean(sd))/np.mean(g)))
