"""Topology of a body-fitted wet mesh after opposing wall nodes coincide."""
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
OLD=Path(__file__).resolve().parent.parent/'2026-12-03-pressure-wall'
sys.path.insert(0,str(OLD))
from stokes import mesh,assemble,MU
from direct import drive
class Layout:
    def __init__(self,n,m,k):
        self.n,self.m,self.k=n,m,k
        h=np.ones((n+1,m+1));h[:,[0,-1]]=0;r=np.ones((n+1,2))
        x,self.t,self.sec,self.nv,wall,_=mesh(h,r,h*0,r*0,n,m,k)
        nv=self.nv
        sj=np.concatenate([np.full(1 if j in (0,m) else k+1,j,int) for j in range(m+1)])
        self.i=np.repeat(np.arange(n+1),nv)
        self.j=np.tile(sj,n+1);self.s=2*self.j/m-1;self.f=x[:,2].copy();self.wall=wall
        self.lower=np.arange(len(x))
        for ii in range(n+1):
            a=ii*nv
            for j in range(m+1):
                width=1 if j in (0,m) else k+1
                self.lower[a:a+width]=a;a+=width
        self.orient=np.sign(np.linalg.det(x[self.t][:,1:]-x[self.t][:,:1]))
        self.nh=(n+1)*(m-1);self.ns=self.nh+2*(n+1)
    def coords(self,h,r):
        return np.column_stack((2*self.i/self.n-1,self.s*r[self.i,(self.s>0).astype(int)],self.f*h[self.i,self.j]))
    def dry_area(self,h,r):
        z=np.linspace(-1,1,self.m+1)[None,:];z=np.where(z<0,z*r[:,:1],z*r[:,1:])
        dry=(h==0);l=dry[:-1,:-1];rr=dry[1:,1:]
        a=(l&rr&dry[:-1,1:])*np.diff(z[:-1],axis=1)
        b=(l&rr&dry[1:,:-1])*np.diff(z[1:],axis=1)
        return float((a+b).sum()/self.n)

class Wet:
    def __init__(self,layout,h):
        self.layout=L=layout;n,m=L.n,L.m
        hnode=h[L.i,L.j];rep=np.where(hnode==0,L.lower,np.arange(len(hnode)))
        raw=rep[L.t];mask=np.all(np.diff(np.sort(raw,axis=1),axis=1)!=0,axis=1)
        self.raw_t=raw=raw[mask];self.original=L.t[mask];self.sign=L.orient[mask]
        nt=len(raw)
        if nt==0:
            self.empty=True;self.path=False;return
        self.empty=False;base=len(rep)
        # Wet tetrahedra are joined only across full wet triangular faces.
        facs=np.array([[0,1,2],[0,1,3],[0,2,3],[1,2,3]])
        f=np.sort(raw[:,facs].reshape(-1,3),axis=1);key=(f[:,0]*base+f[:,1])*base+f[:,2]
        order=np.argsort(key);l=order[:-1];rr=order[1:];shared=(key[l]==key[rr])&np.any(hnode[f[l]]>0,axis=1)
        l=l[shared]//4;rr=rr[shared]//4
        graph=coo_matrix((np.ones(len(l),dtype=bool),(l,rr)),shape=(nt,nt))
        self.nc,self.comp=connected_components(graph,directed=False)
        # Do not weld pressure/velocity at dry points between different wet bodies.
        codes=self.comp[:,None]*base+raw
        ids,inv=np.unique(codes.ravel(),return_inverse=True)
        self.old=ids%base;self.vcomp=ids//base;self.t=inv.reshape(-1,4)
        self.N=N=len(ids)
        ii=L.i[self.old];jj=L.j[self.old];s=L.s[self.old];frac=L.f[self.old]
        self.faces=[]
        # Each section is read on just one side. No double counting at internal planes.
        iraw=L.i[raw];f2=self.t[:,facs].reshape(-1,3);f2i=ii[f2]
        same=(f2i[:,0]==f2i[:,1])&(f2i[:,0]==f2i[:,2]);fi=f2i[:,0];mini=np.repeat(iraw.min(axis=1),4)
        ok=same&((mini==fi)|((fi==n)&(mini==n-1)))
        for i in range(n+1):self.faces.append(f2[ok&(fi==i)])
        left=np.unique(self.vcomp[self.faces[0]]);right=np.unique(self.vcomp[self.faces[-1]])
        self.path=len(np.intersect1d(left,right))>0
        self.floating=np.setdiff1d(np.arange(self.nc),np.union1d(left,right))
        self.half=(iraw.min(axis=1)>=n//2).astype(int)
        self.dry=h==0
        wall=L.wall[self.old]|self.dry[ii,jj];self.wall=wall
        free=np.flatnonzero(~np.tile(wall,3));nf=len(free);self.nf=nf
        I=list(free);J=list(range(nf));val=[1.]*nf
        live=wall&~self.dry[ii,jj]&(jj>0)&(jj<m)
        idx=np.flatnonzero(live);I.extend(2*N+idx);J.extend(nf+ii[idx]*(m-1)+jj[idx]-1);val.extend(frac[idx])
        idx=np.flatnonzero(wall&(s!=0));I.extend(N+idx);J.extend(nf+L.nh+ii[idx]*2+(s[idx]>0));val.extend(s[idx])
        I.extend(range(3*N,4*N));J.extend(range(nf+L.ns,nf+L.ns+N));val.extend(np.ones(N))
        self.T=coo_matrix((val,(I,J)),shape=(4*N,nf+L.ns+N)).tocsc()
    def geom(self,h,r):
        L=self.layout;X=L.coords(h,r);x=X[self.old];t=self.t
        v=x[t];dv=np.linalg.det(v[:,1:]-v[:,:1])*self.sign/6
        if dv.min()<=0:raise ValueError('inverted positive-volume tetrahedron')
        sides=np.bincount(self.half,dv,minlength=2);areas=[];ports=[]
        for i,face in enumerate(self.faces):
            p=x[face];a=np.linalg.norm(np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]),axis=1)/2
            areas.append(a.sum())
            if i in (0,L.n//2,L.n):
                ports.append(np.bincount(face.ravel(),np.repeat(a/3,3),minlength=self.N))
        sh=.75*np.array([areas[0],areas[-1]])
        return x,sides+sh,np.array(ports),sh,dv,np.array(areas)
    def probe(self,M,ports):
        N=self.N;f=np.zeros(4*N);f[:N]=(ports[0]+ports[-1])/2
        free=np.r_[np.tile(~self.wall,3),np.ones(N,bool)]
        for c in self.floating:free[3*N+np.flatnonzero(self.vcomp==c)[0]]=False
        from scipy.sparse.linalg import splu
        u=np.zeros(4*N);u[free]=splu(M[free][:,free].tocsc()).solve(f[free])
        q=ports@u[:N]
        return q
