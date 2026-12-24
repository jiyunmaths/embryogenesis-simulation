import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
a,K,tg=10.,.9,.1; xm=a/(1+(2*K)**-4)
def Nfun(N,S,wk=False):  # equilibrium residual in N, G=S/(1+N^2)
    G=S/(1+N*N); Ge=.5*G+.5*0.22412101425105438 if wk else G
    return a/(1+(S*Ge/K**2)**2)-N
def eqs(S,wk=False):
    x=np.logspace(-4,np.log10(a),20000); f=Nfun(x,S,wk); r=[]
    for i in np.flatnonzero(np.sign(f[:-1])!=np.sign(f[1:])): r.append(brentq(Nfun,x[i],x[i+1],args=(S,wk)))
    return r
print('xm',xm,'eq at 4.5',[(round(n,5),round(4.5/(1+n*n),5)) for n in eqs(4.5)])
print('weakened at 4.5',[(round(n,5),round(4.5/(1+n*n),5)) for n in eqs(4.5,True)])
Ss=np.linspace(.05,20,40000); n=np.array([len(eqs(s)) for s in Ss[::40]])
bi=Ss[::40][n==3]; print('bistable S range approx',bi.min(),bi.max())
# refine folds
def nroots(s): return len(eqs(s))
lo=brentq(lambda s: nroots(s)-2, bi.min()-0.02, bi.min()+0.02) if False else None
for s0,s1 in ((bi.min()-.02,bi.min()),(bi.max(),bi.max()+.02)):
    for _ in range(40):
        m=(s0+s1)/2
        (s0,s1)=(m,s1) if (nroots(m)==3)==(nroots(s0)==3) else (s0,m)
    print('fold near',(s0+s1)/2)
def rhs(t,y,Sf,wk=False):
    N,G=y; S=Sf(t); Ge=.5*G+.5*0.22412101425105438 if wk else G
    return [a/(1+(S*Ge/K**2)**2)-N,(S/(1+N*N)-G)/tg]
gstar=0.22412101425105438
def lab(N,G): return 'N' if (N>.8*xm and G<gstar) else ('G' if (N<.2*xm and G>gstar) else 'I')
hi,lo_=eqs(4.5)[-1],eqs(4.5)[0]
st={'N':[hi,4.5/(1+hi*hi)],'G':[lo_,4.5/(1+lo_*lo_)]}
for name,start,P,dur in (('memory N vs 5.8','N',5.8,.5),('memory G vs 2.0','G',2.0,.5),('switch N vs 8.0','N',8.0,2.5),('switch G vs 0.25','G',.25,2.5),
                         ('persist pulse N vs high? (3u)','N',8.0,3.0)):
    Sf=lambda t,P=P,dur=dur: P if t<dur else 4.5
    sol=solve_ivp(rhs,(0,dur+9),st[start],args=(Sf,),method='LSODA',rtol=1e-10,atol=1e-12,dense_output=True)
    N,G=sol.y[:,-1]; Nw,Gw=sol.sol(dur); print(f'{name}: at withdrawal {lab(Nw,Gw)} end {lab(N,G)} (N {N:.4f} G {G:.4f})')
# fraction of 4.5 sustaining G-high indefinitely: G-high exists for S above lower fold
