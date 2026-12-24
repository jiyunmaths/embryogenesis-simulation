"""Follow-up check (29 Nov): does the fixed-volume one-cell circuit alone decide the reported partial-sham basin outcomes?
States and held ligand are typed from the assessments (terminal_duration, matched_exposure, terminal_hold)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
a,K,tg=10.,.9,.1; xm=a/(1+(2*K)**-4); gs=0.22412101425105438
def rhs(t,y,S): N,G=y; return [a/(1+(S*G/K**2)**2)-N,(S/(1+N*N)-G)/tg]
def saddle(S):
    f=lambda N: a/(1+(S*(S/(1+N*N))/K**2)**2)-N
    x=np.logspace(-3,1,4000); v=f(x); r=[brentq(f,x[i],x[i+1]) for i in np.flatnonzero(np.sign(v[:-1])!=np.sign(v[1:]))]
    return r
def fate(y0,S,T=400):
    s=solve_ivp(rhs,(0,T),y0,args=(S,),method='LSODA',rtol=1e-11,atol=1e-13); N,G=s.y[:,-1]
    return 'N-high' if N>.8*xm else ('G-high' if N<.2*xm else 'unsettled')
S456=2.11326   # held ligand of daughter 100011 at 45.6% (terminal_hold table)
print('equilibria N at S=%.5f:'%S456,[round(n,5) for n in saddle(S456)])
for lab,y in (('duration 13.37 return',(0.78087,1.43488)),('duration 13.38 return',(0.77846,1.43825)),
              ('matched 52% return',(0.856,1.355)),('matched 55% return',(0.754,1.569))):
    print(f'{lab:24s} start {y} -> {fate(y,S456)}')
