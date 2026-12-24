"""Design stage: (1) label-free anchor rules A and B against NG-2's author labels; (2) chance the exit comparison detects a planted movie rate; (3) anchor error effect on the circuit."""
import io,contextlib,sys,numpy as np
sys.path.insert(0,'archive/study-launches/2026-11-24-calibrated-formation/design')
with contextlib.redirect_stdout(io.StringIO()):
    import anchors as A
    import circuit as C
r=A.R['NG-2']; spec,nm,fr,ch,mk,fl,icm=r['m']; ix={n:i for i,n in enumerate(nm)}; l=np.array(['E' if v[0]=='E' else v for v in r['lab']]); I=np.array([ix[n] for n in r['ids']]); O=np.setdiff1d(np.flatnonzero((fr==fr.max())&np.isfinite(mk).all(1)),I); x=mk[I]
lab=np.array([np.median(x[l=='PE'],0)[0],np.median(x[l=='E'],0)[0],np.median(x[l=='E'],0)[1],np.median(x[l=='PE'],0)[1]])
q10,q90=np.quantile(x,[.1,.9],axis=0); med=np.median(mk[O],0)
rules={'labels':lab,'A: ICM q10-q90':np.array([q10[0],q90[0],q10[1],q90[1]]),'B: nonICM median-ICM q90':np.array([med[0],q90[0],med[1],q90[1]])}
for k,a in rules.items():
    p=(x-a[[0,2]])/(a[[1,3]]-a[[0,2]]); 
    for lo,hi in ((.4,.6),(1/3,2/3)):
        c=C.cls(p,lo,hi); print('NG-2 t202 %-26s lines %.2f/%.2f anchors %s | EPI N-only %d/12 wrong(G-only) %d | PE G-only %d/6 wrong %d | DP cell class %d'%(k,lo,hi,a.round(0),(c[l=='E']==1).sum(),(c[l=='E']==2).sum(),(c[l=='PE']==2).sum(),(c[l=='PE']==1).sum(),c[l=='DP'][0]))
def pred(age,half,n=2000,seed=1):
    ai,hi_=(10,50).index(age),(2.3,.5,6.).index(half); rng=np.random.default_rng(seed); o=[]
    for _ in range(n):
        row=[]
        for j,(sn,sg,m) in zip(rng.choice(24,3,replace=False),C.NOISE.values()):
            p=C.pos[0,ai,hi_][:,j,rng.choice(16,m,replace=False)]+rng.normal(size=(17,m,2))*[sn,sg]; c=C.cls(p,.4,.6); un=~np.isin(c[0],(1,2)); nu=max(un.sum(),1)
            row.append((((c[14:17]==1).all(0)&un).sum()/nu,((c[14:17]==2).all(0)&un).sum()/nu))
        o.append(np.mean(row,0))
    return np.array(o)
U={}
for age in (10,50):
    o=pred(age,2.3); U[age]=(np.quantile(o.sum(1),[.025,.975]),np.quantile(o[:,0],.975),np.quantile(o[:,1],.975)); print('circuit age',age,'total exit 95%% %.2f-%.2f, N upper %.2f, G upper %.2f'%(*U[age][0],*U[age][1:]))
up=max(U[a][0][1] for a in U); ug=max(U[a][2] for a in U); rng=np.random.default_rng(2)
for cohort,ms in (('all ICM founders unresolved',(8,11,9)),('60% unresolved',(5,7,5))):
    for rate in (.1,.2,.3,.4,.5,.7):
        h=[];g=[]
        for _ in range(4000):
            pr=rng.beta(rate*9,(1-rate)*9,3); k=[rng.binomial(m,p) for m,p in zip(ms,pr)]; h.append(np.mean([a/m for a,m in zip(k,ms)])>up); g.append(sum(x>0 for x in (rng.binomial(a,.4) for a in k))>=2)
        print('%-28s planted total exit %.1f: P(above circuit 97.5%% = %.2f) %.2f; P(G-only seen in >=2 embryos at 40%% of exits) %.2f'%(cohort,rate,up,np.mean(h),np.mean(g)))
for s in (-.2,-.1,.1,.2):  # anchor error, expressed as scaling of the gap and shift of the low end
    P=C.pos[0,0,0]; p=(P-s)/(1-s) if s>0 else P*(1-s); c=C.cls(p,.4,.6); un=~np.isin(c[0],(1,2)); print('anchor error %+.1f: circuit unresolved %d, N exit %.2f G exit %.2f; mean pG entry %.2f'%(s,un.sum(),((c[14:17]==1).all(0)&un).sum()/un.sum(),((c[14:17]==2).all(0)&un).sum()/un.sum(),p[0,...,1].mean()))
