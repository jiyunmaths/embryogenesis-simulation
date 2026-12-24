# Independent re-implementation of the tetrahedral network from the protocol text.
import numpy as np, itertools as it
from scipy.integrate import solve_ivp
sites=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
E=[(i,j) for i,j in it.combinations(range(6),2) if set(sites[i])&set(sites[j])]
R=lambda V:(3*np.maximum(V,1e-300)/(4*np.pi))**(1/3)
floor=0.01*4*np.pi/3
def run(sign,vent,channels=True,fl=floor):
    w=np.array([1,.6,.25,-.25,-.6,-1]); r=1+.005*sign*w; V=4*np.pi/3*r**3; V*=6*4*np.pi/3/V.sum()
    y=np.concatenate([V,3*V]); active=np.ones(6,bool); t=0; tot=V.sum()
    while t<12:
        def f(t,y):
            V,n=y[:6],y[6:]; c=n/V; p=2/R(V); dV=np.zeros(6); dn=np.zeros(6)
            if channels:
                for i,j in E:
                    if active[i] and active[j]:
                        Q=np.pi*(p[i]-p[j]); up=c[i] if Q>0 else c[j]; dV[i]-=Q; dV[j]+=Q; dn[i]-=Q*up; dn[j]+=Q*up
            if vent and active[0]:
                q=.02*4*np.pi*R(V[0])**2*p[0]; dV[0]-=q; dn[0]-=q*c[0]
            return np.concatenate([dV,dn])
        evs=[]
        for k in range(6):
            e=(lambda k: (lambda t,y: y[k]-fl))(k); e.terminal=True; e.direction=-1; evs.append(e)
        s=solve_ivp(f,(t,12),y,events=[evs[k] for k in range(6) if active[k]],rtol=1e-10,atol=1e-12,method='DOP853')
        t,y=s.t[-1],s.y[:,-1].copy()
        if s.status==1:
            act=[k for k in range(6) if active[k]]
            for idx,te in zip(act,s.t_events):
                if len(te): active[idx]=False
    V=y[:6]; return sites[V.argmax()], 100*V.max()/V.sum(), 100*(1-V.sum()/tot)
for vent in (False,True):
    for ch in (True,False):
        for sgn in (1,-1):
            print('vent' if vent else 'sealed','open' if ch else 'blocked',sgn, '%s share %.2f%% lost %.2f%%'%run(sgn,vent,ch))
