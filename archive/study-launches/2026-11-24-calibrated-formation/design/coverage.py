"""Design stage: follow-up coverage only. Counts of scheduled readings; no marker value is used except finiteness and the flag."""
import io,contextlib,sys,numpy as np
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()): import anchors as A
for u in ('NG-2','NG-5','NG-7'):
    r=A.R[u]; spec,nm,fr,ch,mk,fl,icm=r['m']; e=r['ent']; ok=np.isfinite(mk).all(1)&~fl
    for name,mask in (('ICM-subtree',r['base']&icm),('all',r['base'])):
        n=0; full=0; w=[]; div=0
        for i in np.flatnonzero(mask):
            live=[(i,1.,1*ok[i],0)]; n+=1; ent=1*ok[i]
            for f in range(e+1,e+65):
                nx=[]
                for j,wt,a,b in live:
                    for k in ch[j]:
                        h=(f-e)
                        q=(h%4==0)*ok[k]; nx.append((k,wt/len(ch[j]),a+q*(h<=8),b+q*(h>=56)))
                live=nx
            w.append(sum(wt for _,wt,a,b in live if a>=2 and b>=2)); div+=len(live)>1
        print(u,name,'founders',n,'divided within 16 h',div,'founder weight scorable (>=2 entry, >=2 end readings): %.2f of %d'%(sum(w),n),'| last frame',fr.max(),'entry+64 =',e+64)
