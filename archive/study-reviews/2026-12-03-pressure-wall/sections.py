"""No-slip parabolic-in-height Galerkin approximation on each arbitrary cross section."""
import numpy as np
from numba import njit
@njit(cache=False)
def tri(lo,diag,up,rhs):
    b=diag.copy();v=rhs.copy()
    for j in range(1,len(v)):
        l=lo[j]/b[j-1]; b[j]-=l*up[j-1];v[j]-=l*v[j-1]
    v[-1]/=b[-1]
    for j in range(len(v)-2,-1,-1):v[j]=(v[j]-up[j]*v[j+1])/b[j]
    return v
@njit(cache=False)
def sectional(h,r):
    N,m=h.shape;m-=1;ds=2/m;G=np.zeros(N);A=np.zeros(N)
    for i in range(N):
        d=np.zeros(m+1);e=np.zeros(m+1);f=np.zeros(m+1)
        for j in range(m):
            dz=r[i,int(j>=m//2)]*ds;v=h[i,j];u=h[i,j+1]
            A[i]+=(u+v)*dz/2
            if u+v==0:continue
            hz=(u-v)/dz
            for t in [.21132486540518713,.7886751345948129]:
                a=1-t;hh=a*v+t*u;mass=(16/3+.8*hz*hz)/hh
                c=.02*dz/2;grad=(8/15)*hh/(dz*dz);cross=(4/15)*hz/dz
                d[j]+=c*(grad-2*cross*a+mass*a*a);d[j+1]+=c*(grad+2*cross*t+mass*t*t)
                e[j]+=c*(-grad+cross*(a-t)+mass*a*t)
                f[j]+=dz/3*hh*a;f[j+1]+=dz/3*hh*t
        lo=np.zeros(m+1);lo[1:]=e[:-1];up=e.copy()
        for j in range(m+1):
            if h[i,j]==0:
                lo[j]=0;up[j]=0;d[j]=1;f[j]=0
                if j>0:up[j-1]=0
                if j<m:lo[j+1]=0
        G[i]=f@tri(lo,d,up,f)
    return G,A
@njit(cache=False)
def edges(G,dx):
    result=np.zeros(len(G)-1)
    for i in range(len(result)):
        if min(G[i],G[i+1])>0:result[i]=(2/dx)/(1/G[i]+1/G[i+1])
    return result
def snapshot(h,r,dh,dr,head):
    n=len(h)-1;dx=2/n;m=h.shape[1]-1
    k,a=sectional(h,r);g=edges(k,dx)
    Ad=np.zeros(n+1)
    for j in range(2):
        sl=slice(j*(m//2),(j+1)*(m//2)+1)
        Ad+=np.trapezoid(dh[:,sl],dx=2/m,axis=1)*r[:,j]+np.trapezoid(h[:,sl],dx=2/m,axis=1)*dr[:,j]
    w=np.full(n+1,dx);w[[0,-1]]/=2
    # Qleft - Qright = total chamber-to-neck filling. Edges are mid-segment fluxes.
    need=np.cumsum(w*Ad)[:-1]
    q=(head+sum(need/g))/sum(1/g)
    edge=q-need;p=np.r_[head/2,head/2-np.cumsum(edge/g)]
    return dict(flow=np.array([q,(edge[n//2-1]+edge[n//2])/2,q-sum(w*Ad)]),mean_p=sum(w*a*p)/sum(w*a),p=p,
                volume_rate=sum(w*Ad))
