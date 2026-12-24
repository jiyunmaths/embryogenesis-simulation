# Independent re-implementation from the protocol text only (not the repo solver).
import numpy as np
from scipy.integrate import solve_ivp
R=lambda V:(3*V/(4*np.pi))**(1/3); A=lambda V:4*np.pi*R(V)**2; P=lambda V:2/R(V)
def rhs(t,y,Lp=0,j=0,k=0,g=0,ks=0,npk=2):
    V=y[:npk]; n=y[npk:]; c=n/V; p=P(V); a=A(V)
    dV=a*Lp*(c-1-p)-a*k*p; dn=a*j-a*k*p*c
    if npk==2:
        Q=g*(p[0]-p[1]); up=c[0] if Q>0 else c[1]; J=Q*up+ks*(c[0]-c[1])
        dV=dV+np.array([-Q,Q]); dn=dn+np.array([-J,J])
    return np.concatenate([dV,dn])
V0=4*np.pi/3
def two(ratio,**kw):
    tot=2*V0; r2=(tot/(4*np.pi/3)/(1+ratio**3))**(1/3); r1=ratio*r2
    V=np.array([4*np.pi/3*r1**3,4*np.pi/3*r2**3]); return V, np.concatenate([V,3*V])
# closed unequal half-time
V,y0=two(1.01); small=V.argmin()
ev=lambda t,y,*a: y[small]-V[small]/2; ev.terminal=True
s=solve_ivp(rhs,(0,6),y0,args=(0,0,0,np.pi,0,2),events=ev,rtol=1e-12,atol=1e-14,method='DOP853')
print('closed 1%% half-time %.8f'%s.t_events[0][0])
# linear rate
V,y0=two(1.0001); s=solve_ivp(rhs,(0,.5),y0,args=(0,0,0,np.pi,0,2),rtol=1e-13,atol=1e-15,method='DOP853',dense_output=True)
d0=abs(V[0]-V[1]); d1=abs(np.diff(s.sol(.5)[:2]))[0]; print('rate %.6f'%(np.log(d1/d0)/.5))
# pump + bath
for g in (np.pi,.01*np.pi):
    V,y0=two(1.01); s=solve_ivp(rhs,(0,3.26573),y0,args=(.08,.025,0,g,.1,2),rtol=1e-12,atol=1e-14,method='DOP853')
    v=s.y[:2,-1]; print('pump+bath g=%.4f larger share %.4f%%'%(g,100*v.max()/v.sum()))
# one pocket
y0=np.array([V0,3*V0])
f=lambda k: (lambda t,y: rhs(t,y,.08,.025,k,0,0,1))
s=solve_ivp(f(0),(0,6),y0,rtol=1e-12,atol=1e-14,method='DOP853'); print('sealed V(6) %.3f'%s.y[0,-1])
ev2=lambda t,y: y[0]-V0/2; ev2.terminal=True
s=solve_ivp(f(.02),(0,6),y0,events=ev2,rtol=1e-12,atol=1e-14,method='DOP853'); print('leaky half-time',s.t_events[0])
