"""Overdamped opening field and mobile left and right rim on a supported strip."""
import numpy as np
from numba import njit
R0=.78
K,AD,ETA=40.,6.,24.
TX,TS=.40,1.25
KR,TR,DR=32.,.65,12.

@njit(cache=False)
def run(n,step,sample,kind):
    ns=2*n; dx=2/n; ds=2/ns; stride=round(sample/step)
    assert abs(stride*step-sample)<1e-10
    ntime=round(14/step); assert ntime%stride==0
    N=ntime//stride+1
    H=np.zeros((N,n+1,ns+1)); R=np.full((N,n+1,2),R0)
    wd=np.zeros((N,2))
    h=H[0].copy(); r=R[0].copy(); u=h.copy(); v=r.copy()
    F=np.zeros_like(h); wgt=np.ones_like(h); wx=np.ones(n+1)*dx
    wx[0]*=.5; wx[n]*=.5
    for i in range(n+1):
        x=-1+i*dx
        for j in range(ns+1):
            s=-1+j*ds
            F[i,j]=(1+.17*np.cos(np.pi*x))*(1+(.24 if kind!='mirror' else -.24)*s)
            wgt[i,j]=ds*(.5 if j==0 or j==ns else 1)
    work=diss=0.; close=-1.
    for it in range(ntime):
        tm=(it+.5)*step
        P=(3. if kind=='subthreshold' else 24.) if 1<=tm<7 else 0.
        for i in range(n+1):
            il=abs(i-1); ir=n-abs(n-i-1)
            for side in range(2):
                a=0. if kind=='pinned' or kind=='blocked' else 1.
                uptake=0.
                for j in range(side*n,(side+1)*n+1):
                    uptake+=ds*(.5 if j==n or j==0 or j==ns else 1.)*F[i,j]*h[i,j]
                v[i,side]=r[i,side]+step*a*(P*uptake-KR*(r[i,side]-R0)+TR*(r[ir,side]+r[il,side]-2*r[i,side])/dx**2)/DR
                v[i,side]=min(1.,v[i,side])
            for j in range(1,ns):
                radius=r[i,int(j>n)] if j!=n else (r[i,0]+r[i,1])/2
                deriv=(P*F[i,j]*radius/R0-AD-K*h[i,j]
                       +TX*(h[il,j]+h[ir,j]-2*h[i,j])/dx**2
                       +TS*(h[i,j-1]+h[i,j+1]-2*h[i,j])/ds**2)/ETA
                u[i,j]=0. if kind=='blocked' else max(0.,h[i,j]+step*deriv)
        for i in range(n+1):
            for j in range(1,ns):
                ro=r[i,int(j>n)] if j!=n else (r[i,0]+r[i,1])/2
                rn=v[i,int(j>n)] if j!=n else (v[i,0]+v[i,1])/2
                work+=wx[i]*ds*P*F[i,j]*(rn*u[i,j]-ro*h[i,j])
                diss+=wx[i]*ds*R0*ETA*(u[i,j]-h[i,j])**2/step
            for a in range(2):
                diss+=wx[i]*DR*(v[i,a]-r[i,a])**2/step
        if tm>=7 and close<0 and h.max()>0 and u.max()==0:close=(it+1)*step
        h,u=u,h; r,v=v,r
        if (it+1)%stride==0:
            k=(it+1)//stride; H[k]=h; R[k]=r; wd[k,0]=work; wd[k,1]=diss
    return H,R,wd,close

def energy(h,r):
    n=len(h)-1;dx=2/n;ds=1/n;wx=np.ones(n+1)*dx;wx[[0,-1]]*=.5
    E=R0*(np.sum(wx[:,None]*ds*(K*h*h/2+AD*h))
          +TX/2*np.sum(np.diff(h,axis=0)**2)*ds/dx
          +TS/2*np.sum(wx[:,None]*np.diff(h,axis=1)**2)/ds)
    return E+KR/2*np.sum(wx[:,None]*(r-R0)**2)+TR/2*np.sum(np.diff(r,axis=0)**2)/dx
