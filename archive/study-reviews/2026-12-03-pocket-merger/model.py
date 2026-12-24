"""Event-localized fusion of two-cap lenses on finite shared power-cell edges."""
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from prepare import pn,m,calibrate
VSP=4*np.pi/3
def cap_coeff(theta):
    u=np.tan(np.deg2rad(theta/2));return np.pi*u*(3+u*u)/3
def conversion(v,R,scale,theta):
    cal=calibrate(); C=cap_coeff(theta)
    if scale=='primary':return .01*VSP*R**3/v.sum()
    area=cal['areas'][{'small_area':320,'large_area':260}[scale]]
    return C*(area/np.pi)**1.5/np.median(v)
class EdgeTest:
    def __init__(self,z):
        self.i,self.j=z['edges'].T;start,end=z['vertices'][z['ends']].transpose(1,0,2)
        u=end-start;self.length=np.linalg.norm(u,axis=1);u/=self.length[:,None]
        def project(x):
            a=x-start;p=np.einsum('ij,ij->i',a,u)
            return p,np.linalg.norm(a-p[:,None]*u,axis=1)
        self.p,self.d=project(z['x'][self.i]);self.q,self.e=project(z['x'][self.j])
    def margins(self,rad,ix):
        ri,rj=rad[self.i[ix]],rad[self.j[ix]];p,d,q,e,L=self.p[ix],self.d[ix],self.q[ix],self.e[ix],self.length[ix]
        h=np.sqrt(np.maximum((ri-d)*(ri+d),0));j=np.sqrt(np.maximum((rj-e)*(rj+e),0))
        overlap=np.minimum(np.minimum(p+h,q+j),L)-np.maximum(np.maximum(p-h,q-j),0.)
        return np.minimum(np.minimum(ri-d,rj-e),overlap)
def combine(old,i,j):
    ng=int(old.max())+1
    a=coo_matrix((np.ones(len(i)),(old[i],old[j])),shape=(ng,ng)).tocsr()
    _,new=connected_components(a,directed=False);return new[old]
def system(z,labels,local,strength):
    n=len(local);ng=labels.max()+1;total=np.bincount(labels,local,minlength=ng);weights=local/total[labels]
    if ng==n:K=.003*z['k']
    else:
        K=.003*np.bincount((ng*labels[:,None]+labels[None,:]).ravel(),weights=z['k'].ravel(),minlength=ng*ng).reshape(ng,ng)
    gamma=z['gamma'];assert np.ptp(gamma)==0
    w0=z['initial'].sum()
    def terms(y):
        v=y[:-1];p,dp,_,_=pn.pv_laws(v,gamma[0]);lv=v[labels]*weights
        _,_,area,da=pn.pv_laws(lv,gamma)
        q,dq,col=m.pump(lv,p[labels],np.zeros(n),area,da,strength,13,True,w0)
        # dQ/dVgroup has a local area term and a common-pressure term; shell derivative is dense.
        b=lambda x:np.bincount(labels,x,minlength=ng)
        shell=m.P_STALL/(m.R_INF-1)*max(0,v.sum()/w0-1)
        active=(p+shell)<m.P_STALL
        diag=b(dq*weights)-b(13*pn.J_PUMP*strength*area)*dp*active/m.P_STALL
        return p,dp,b(q),diag,b(col)
    def rhs(t,y):
        p,_,q,_,_=terms(y);return np.r_[q-K@(p-p[0]),q.sum()]
    def jac(t,y):
        _,dp,_,d,c=terms(y);j=np.zeros((ng+1,ng+1));j[:-1,:-1]=c[:,None]-K*dp
        j[np.arange(ng),np.arange(ng)]+=d;j[-1,:-1]=c.sum()+d;return j
    return total,weights,rhs,jac

def simulate(z,geom,strength,alpha,theta,enabled,clock):
    edge=EdgeTest(geom);n=len(z['initial']);v=z['initial'].copy();w0=v.sum()
    env=VSP*float(geom['R'])**3;C=cap_coeff(theta);factor=(alpha/C)**(1/3)
    rad=lambda lv:factor*np.cbrt(np.maximum(lv,0))
    step,rtol,atol=(.1,1e-8,1e-10) if clock=='fine' else (.2,1e-6,1e-8)
    t=0.;pump=0.;labels=np.arange(n);events=[];samples=np.arange(451)/5
    V=np.full((451,n),np.nan);G=np.full((451,n),-1,np.int32);P=np.full(451,np.nan)
    budget=0.;merge_err=0.;censor=None
    while True:
        if enabled:
            ix=np.flatnonzero(labels[edge.i]!=labels[edge.j]);hit=ix[edge.margins(rad(v),ix)>=-1e-8]
            if len(hit):
                orig=np.unique(labels).size;labels=combine(labels,edge.i[hit],edge.j[hit])
                after=np.bincount(labels,v);res=abs(after.sum()-v.sum())/w0;merge_err=max(merge_err,res)
                events.append(dict(t=float(t),joined=int(orig-len(after)),edges=hit.tolist(),water=float(v.sum())))
        ix=np.flatnonzero(labels[edge.i]!=labels[edge.j]);ng=labels.max()+1
        totals,weights,rhs,jac=system(z,labels,v,strength)
        ids=np.full(ng,n);np.minimum.at(ids,labels,np.arange(n));face_ids=ids[labels]
        def touch(t,y):return np.max(edge.margins(rad(y[:-1][labels]*weights),ix))
        def limit(t,y):return env/alpha-y[:-1].sum()
        touch.terminal=True;touch.direction=1;limit.terminal=True;limit.direction=-1
        ev=[limit]+([touch] if enabled and len(ix) else [])
        if t>=90-1e-12:
            V[-1]=v;G[-1]=face_ids;P[-1]=pump;break
        sol=solve_ivp(rhs,(t,90),np.r_[totals,pump],method='LSODA',jac=jac,rtol=rtol,atol=atol,
                      max_step=step,events=ev,dense_output=True)
        if not sol.success or not np.isfinite(sol.y).all() or np.min(sol.y[:-1])<=0:raise ValueError(sol.message)
        end=sol.t[-1];mask=(samples>=t-1e-11)&(samples<=end+1e-11)
        if mask.any():
            vals=sol.sol(np.clip(samples[mask],t,end))
            V[mask]=vals[:-1].T[:,labels]*weights;G[mask]=face_ids;P[mask]=vals[-1]
        budget=max(budget,np.max(abs(sol.y[:-1].sum(axis=0)-w0-sol.y[-1]))/w0)
        v=sol.y[:-1,-1][labels]*weights;pump=sol.y[-1,-1]
        if len(sol.t_events[0]):censor=float(end);break
        if not enabled or len(ev)==1 or not len(sol.t_events[1]):break
        if end<=t+1e-12:raise ValueError(('event without progress',t))
        t=end
    mask=np.isfinite(P);assert np.array_equal(mask,np.arange(len(mask))<mask.sum())
    return dict(V=V[mask],G=G[mask],P=P[mask],T=samples[mask],budget=float(budget),merge_error=float(merge_err),
                censor=censor,events=events,alpha=alpha,env=env,initial=z['initial'])
