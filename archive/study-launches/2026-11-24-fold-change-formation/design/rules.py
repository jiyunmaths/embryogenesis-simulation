"""Design stage. Candidate rules, tried only on NG-2 (labels), the saved circuit and synthetic populations.
Part A: does an embryo's last two hours contain both resolved classes? Part B: own-entry fold change per marker."""
import numpy as np
from benchmarks.stage_response import calibrated_formation_check as C
MINC,RATIO,SEP=3,.5,3.
def split(x):
    """Two groups by 2-means on standardised contrast log x_N - log x_G, label-free; returns boolean 'NANOG-side'."""
    c=np.log(np.clip(x[:,0],1e-9,None)); g=np.log(np.clip(x[:,1],1e-9,None)); z=(c-c.mean())/c.std()-(g-g.mean())/g.std()
    s=np.sort(z); best=min(range(1,len(s)),key=lambda k:s[:k].var()*k+s[k:].var()*(len(s)-k)); return z>=s[best]
def exists(x,se):
    """x above floor (cell,marker), clipped at its SE. Both groups large enough, both channels differ in opposite directions by a ratio and by noise."""
    x=np.maximum(x,se); n=split(x); out=dict(nN=int(n.sum()),nG=int((~n).sum()))
    if min(out['nN'],out['nG'])<MINC: return False,out
    a,b=np.median(x[n],0),np.median(x[~n],0); out.update(N=b[0]/a[0],G=a[1]/b[1],gap=((a[0]-b[0])/se[0],(b[1]-a[1])/se[1]))
    return bool(out['N']<=RATIO and out['G']<=RATIO and min(out['gap'])>=SEP),out
if __name__=='__main__':
    rng=np.random.default_rng(3)
    m=C.load_movie('NG-2'); x=m['markers']; ok=np.isfinite(x).all(1); fl=np.quantile(x[ok],.05,axis=0); j=C.jitter(m)
    def tracks(m):
        rows=[]
        for t in m['terminal']:
            i=t; v=[]
            while m['frames'][i]>m['frames'].max()-8:
                if np.isfinite(m['markers'][i]).all(): v.append(m['markers'][i])
                p=m['parents'][i]; 
                if not len(np.atleast_1d(p)) or p is None or (np.isscalar(p) and p<0): break
                q=int(np.atleast_1d(p)[0])
                if len(m['children'][q])!=1: break
                i=q
            rows.append((np.mean(v,0) if v else np.full(2,np.nan),len(v)))
        return np.array([r[0] for r in rows]),np.array([r[1] for r in rows])
    X,n=tracks(m); lab=np.array(['E' if v.startswith('EPI') else v for v in m['labels']])
    print('NG-2 readings per terminal cell',np.bincount(n)); se=j/np.sqrt(3)
    for df in (-4,0,4):
        r,o=exists(X-fl-df,se); s=split(np.maximum(X-fl-df,se)); print('NG-2 floor %+d'%df,r,{k:np.round(v,2) for k,v in o.items()},'EPI on N side',(s&(lab=='E')).sum(),'/',(lab=='E').sum(),'PE on G side',(~s&(lab=='PE')).sum(),'/',(lab=='PE').sum(),'DP on N side',s[lab=='DP'])
    # circuit at hours 14-16 with the two test embryos' relative noise
    with np.load(C.CIRCUIT) as z: a=z['markers'][0]
    rel=np.array([.19,.21])/np.sqrt(3)                       # jitter / mean entry level above floor, worst of NG-5/7
    for ai,age in enumerate(C.AGES):
        for hi,h in enumerate(C.HALF[:2]):
            hit=[]
            for k in range(a.shape[3]):
                for _ in range(20):
                    e=a[ai,hi,14:,k].mean(0); s_=rel*e.mean(0); hit.append(exists(e+rng.normal(size=e.shape)*s_,s_)[0])
            print('circuit age',age,'half',h,'embryos passing the existence rule %.3f'%np.mean(hit))
    # synthetic: planted resolved classes, graded anticorrelated continuum, independent spreads, uniform coexpression
    def trial(make,n,noise,reps=1000): return np.mean([exists(*make(n,noise)) [0] for _ in range(reps)])
    def noisy(v,noise): s_=noise*v.mean(0); return v+rng.normal(size=v.shape)*s_,s_
    def planted(frac,low):
        def f(n,nz):
            k=rng.binomial(n,frac); v=np.ones((n,2)); v[:k,1]=low; v[k:,0]=low; return noisy(v*np.exp(rng.normal(size=v.shape)*.3),nz)
        return f
    def cont(rho,sd):
        def f(n,nz):
            z=rng.normal(size=(n,2)); z[:,1]=rho*z[:,0]+np.sqrt(1-rho**2)*z[:,1]; return noisy(np.exp(sd*z),nz)
        return f
    for nz in (.05,.12,.2):
        nzv=np.array([nz,nz])
        print('noise/mean %.2f'%nz,'planted low .25: frac .5 %.2f, frac .25 %.2f | low .45 frac .5 %.2f | uniform coexpression SD .3 %.3f | independent SD .5 %.3f | anticorrelated rho -.6 SD .5 %.3f | rho -.9 SD .6 %.3f | positively correlated .6 SD .5 %.3f'%(
            trial(planted(.5,.25),21,nzv),trial(planted(.25,.25),21,nzv),trial(planted(.5,.45),21,nzv),trial(cont(0,.3),21,nzv),trial(cont(0,.5),21,nzv),trial(cont(-.6,.5),21,nzv),trial(cont(-.9,.6),21,nzv),trial(cont(.6,.5),21,nzv)))
