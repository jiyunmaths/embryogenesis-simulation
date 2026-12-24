"""Quasi-steady Reynolds FEM on the actual neck footprint; lengths in micrometres."""
from functools import lru_cache
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import connected_components
MU=.02

@lru_cache(maxsize=None)
def grid(n,m):
    x,s=np.meshgrid(np.linspace(-1,1,n+1),np.linspace(-1,1,m+1),indexing='ij')
    ix=np.arange(x.size).reshape(x.shape)
    a,b,c,d=[p.ravel() for p in (ix[:-1,:-1],ix[1:,:-1],ix[1:,1:],ix[:-1,1:])]
    p=np.indices((n,m)).sum(axis=0).ravel()%2==0
    tri=np.concatenate([np.c_[a[p],b[p],c[p]],np.c_[a[p],c[p],d[p]],np.c_[a[~p],b[~p],d[~p]],np.c_[b[~p],c[~p],d[~p]]])
    return x,s,tri

def conduct(h,r):
    n,m=np.array(h.shape)-1
    if np.any(np.max(h,axis=1)==0):return 0.,0.
    x,s,tri=grid(n,m);z=np.where(s<0,s*r[:,0:1],s*r[:,1:2])
    v=h.ravel()[tri]
    # Exact triangle mean of the cube of the linearly interpolated height.
    v1,v2,v3=v.T
    k=(v.sum(1)*np.sum(v*v,axis=1)+v1*v2*v3)/(10*12*MU)
    xyz=np.stack((x.ravel(),z.ravel()),axis=1)[tri]; delta=xyz[:,1:]-xyz[:,:1]
    det=delta[:,0,0]*delta[:,1,1]-delta[:,0,1]*delta[:,1,0]
    assert np.min(det)>0
    Gx=np.stack((delta[:,0,1]-delta[:,1,1],delta[:,1,1],-delta[:,0,1]),axis=1)
    Gz=np.stack((delta[:,1,0]-delta[:,0,0],-delta[:,1,0],delta[:,0,0]),axis=1)
    a=(k/(2*det))[:,None,None]*(Gx[:,:,None]*Gx[:,None,:]+Gz[:,:,None]*Gz[:,None,:])
    rr=np.broadcast_to(tri[:,:,None],a.shape);cc=np.broadcast_to(tri[:,None,:],a.shape)
    K=coo_matrix((a.ravel(),(rr.ravel(),cc.ravel())),shape=(x.size,x.size)).tocsr();K.eliminate_zeros()
    left=np.zeros_like(x,dtype=bool);left[0]=True;left=left.ravel(); right=np.zeros_like(x,dtype=bool);right[-1]=True;right=right.ravel()
    active=K.diagonal()>0
    if not active.all():
        _,com=connected_components(K,directed=False)
        both=np.intersect1d(com[left],com[right]);active &= np.isin(com,both)
    free=active&~(left|right);p=(active&left).astype(float)
    if not free.any():return 0.,0.
    p[free]=spsolve(K[free][:,free],-(K@p)[free]);J=K@p
    # Galerkin energy for unit pressure drop; check against BOTH boundary reactions.
    g=np.sum(k*det/2*((np.sum(Gx*p[tri],axis=1)/det)**2+(np.sum(Gz*p[tri],axis=1)/det)**2))
    return g,max(abs(J[left].sum()-g),abs(J[right].sum()+g))/max(g,1e-200)

def sections(h,r):
    m=h.shape[1]-1
    return (np.trapezoid(h[:,:m//2+1],dx=2/m,axis=1)*r[:,0]
             +np.trapezoid(h[:,m//2:],dx=2/m,axis=1)*r[:,1])

def stores(h,r):
    a=sections(h,r);n=len(a)-1
    # Each linear shoulder adds half its length times the end area.
    return np.array([np.trapezoid(a[:n//2+1],dx=2/n)+.75*a[0],
                     np.trapezoid(a[n//2:],dx=2/n)+.75*a[-1]])

def exchange(t,G,storage,arm):
    X=np.zeros(len(t));q=np.zeros(len(t)-1);V=np.zeros((len(t),2));W=0.;D=0.
    for k,d in enumerate(np.diff(t)):
        mid=(t[k]+t[k+1])/2
        head=float(1<=mid<7)
        if arm=='negative' or (arm=='reverse' and mid>=4):head=-head
        if arm=='zero':head=0.
        # Compliance is based on actually remaining chamber volumes.
        F=head+.12*np.mean(storage[k:k+2,1]-storage[k:k+2,0]);g=(G[k]+G[k+1])/2
        dx=(F/.24-X[k])*(-np.expm1(-d*g*.24))
        X[k+1]=X[k]+dx;q[k]=dx/d
        W+=F*dx; D+=(F-.12*(X[k]+X[k+1]))*dx
    V[:,0]=6-X-storage[:,0];V[:,1]=6+X-storage[:,1]
    return X,q,V,W,D

def ref_stokes(z,h,nv):
    # Independent P1 Dirichlet Poisson solution in a straight, no-slip extrusion
    # of the actual central section. Discard coincident vertices at closed tips.
    z=np.asarray(z);h=np.asarray(h)
    pos=np.where(h>0)[0];lo=max(0,pos[0]-1);hi=min(len(z)-1,pos[-1]+1)
    z=z[lo:hi+1];h=h[lo:hi+1]
    xy=[];lines=[]
    for zi,hh in zip(z,h):
        pts=[(zi,0.)] if hh==0 else [(zi,hh*y) for y in np.linspace(-.5,.5,nv+1)]
        lines.append(np.arange(len(xy),len(xy)+len(pts)));xy.extend(pts)
    T=[]
    for l,u in zip(lines,lines[1:]):
        if len(l)==1:T.extend((l[0],b,c) for b,c in zip(u[:-1],u[1:]))
        elif len(u)==1:T.extend((a,u[0],d) for a,d in zip(l[:-1],l[1:]))
        else:
            for a,b,c,d in zip(l[:-1],u[:-1],u[1:],l[1:]):T.extend([(a,b,c),(a,c,d)])
    tri=np.array(T);w=np.array(xy)[tri];A=w[:,1:]-w[:,:1];det=np.abs(np.linalg.det(A));g=np.linalg.inv(A).transpose(0,2,1)
    g=np.concatenate((-g.sum(axis=1,keepdims=True),g),axis=1);k=det[:,None,None]/2*(g@g.transpose(0,2,1))
    rr=np.broadcast_to(tri[:,:,None],k.shape);cc=np.broadcast_to(tri[:,None,:],k.shape)
    K=coo_matrix((k.ravel(),(rr.ravel(),cc.ravel())),shape=(len(xy),len(xy))).tocsr()
    rhs=np.bincount(tri.ravel(),weights=np.repeat(det/6,3),minlength=len(xy))
    free=np.concatenate([l[1:-1] for l in lines]);u=spsolve(K[free][:,free],rhs[free]/MU)
    return float(u@rhs[free])
