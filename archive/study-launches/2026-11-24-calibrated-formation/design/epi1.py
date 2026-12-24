"""Design stage: EPI1 lists as within-embryo anchors; validate the NANOG-only rule for the GATA6-high anchor against NG-2's PE labels. No formation score."""
import io,contextlib,re,sys,numpy as np
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()): import anchors as A
sec={}
for c in A.src.split("Tree = load('")[1:]:
    n=c.split("'")[0]
    if re.match(r'NG-[2457]_',n): sec[n]=c
def names(c,k): return re.findall(r"'([^']+)'",re.search(r'Tree\.'+k+r'\s*=\s*\{(.*?)\};',c,re.S).group(1))
def auc(a,b): return np.mean([(x>y)+.5*(x==y) for x in a for y in b])
for key,u in (('NG-2_graph_signal_t1_t184.mat','NG-2'),('NG-4_graph_signal_t1_t160.mat','NG-4'),('NG-5_graph_signal_t1_t176.mat','NG-5'),('NG-7_graph_signal_t1_t136.mat','NG-7')):
    spec,nm,fr,ch,mk,fl,icm=A.R[u]['m']; ok=np.isfinite(mk).all(1)&~fl; e,ic=names(sec[key],'final_EPI1_names'),names(sec[key],'final_ICM_names'); ix={n:i for i,n in enumerate(nm)}
    miss=[n for n in e+ic if n not in ix]; T={int(fr[ix[n]]) for n in ic if n in ix}
    print(u,key,'EPI1',len(e),'ICM',len(ic),'EPI1 subset',set(e)<=set(ic),'missing',len(miss),'frames',T)
    if len(T)!=1: continue
    T=T.pop(); t=fr==T; I=np.array([ix[n] for n in ic]); I=I[ok[I]]; E=np.array([ix[n] for n in e],int); E=E[ok[E]]; O=np.flatnonzero(t&ok&~np.isin(np.arange(len(nm)),[ix[n] for n in ic])); rest=np.setdiff1d(I,E)
    fl0=np.quantile(mk[t&ok],.05,axis=0); print('   joint: ICM %d EPI1 %d rest %d nonICM %d | q5 floor N %.1f G %.1f'%(len(I),len(E),len(rest),len(O),*fl0))
    if len(E)<3: continue
    lowN=np.median(mk[O,0]); hiN=np.median(mk[E,0]); p=(mk[:,0]-lowN)/(hiN-lowN); print('   NANOG: nonICM med %.1f, EPI1 med %.1f; EPI1 p range %.2f-%.2f; rest sorted p %s'%(lowN,hiN,p[E].min(),p[E].max(),np.sort(p[rest]).round(2)))
    P=rest[p[rest]<.5]; print('   GATA6: EPI1 med %.1f (range %.0f-%.0f); ICM with NANOG p<.5: n %d med %.1f (range %s); AUC vs EPI1 %.2f; AUC nonEPI1 vs EPI1 %.2f'%(np.median(mk[E,1]),mk[E,1].min(),mk[E,1].max(),len(P),np.median(mk[P,1]) if len(P) else np.nan,np.sort(mk[P,1]).round(0) if len(P) else None,auc(mk[P,1],mk[E,1]) if len(P) else np.nan,auc(mk[rest,1],mk[E,1])))
# NG-2 long: check rule against author fates
r=A.R['NG-2']; spec,nm,fr,ch,mk,fl,icm=r['m']; ix={n:i for i,n in enumerate(nm)}; l=np.array(r['lab']); I=np.array([ix[n] for n in r['ids']]); O=np.setdiff1d(np.flatnonzero((fr==fr.max())&np.isfinite(mk).all(1)),I)
lowN=np.median(mk[O,0]); hiN=np.median(mk[I[l=='EPI-1'],0]); p=(mk[I,0]-lowN)/(hiN-lowN)
print('NG-2 t202: labels with p_N',sorted([(round(float(a),2),b,round(float(g))) for a,b,g in zip(p,l,mk[I,1])]))
