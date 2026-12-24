"""Augmented MINI Stokes with exact finite-step metric source on an axial slab mesh."""
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import coo_matrix,diags,bmat,eye,kron,block_diag,vstack,hstack,csc_matrix
from scipy.sparse.linalg import splu
from scipy.interpolate import RegularGridInterpolator
HERE=Path(__file__).resolve().parent
PRE=HERE.parent/'2026-12-03-local-contact';sys.path.insert(0,str(PRE))
from study import Layout,Wet,MU,ARC,sha,put,get,OLD
from stokes import assemble
def split(z,indices,factor):
    return np.r_[np.concatenate([np.linspace(a,b,factor+1 if i in indices else 2)[:-1] for i,(a,b) in enumerate(zip(z[:-1],z[1:]))]),z[-1]]
def weights(a):
    d=np.diff(a);return np.r_[d[0]/2,(d[:-1]+d[1:])/2,d[-1]/2]
def lap(a,w):
    d=np.diff(a);B=diags([-np.ones(len(d)),np.ones(len(d))],[0,1],shape=(len(d),len(a)))
    return -diags(1/w)@B.T@diags(1/d)@B
class Grid(Layout):
    def __init__(self,xx,ss,k):
        super().__init__(len(xx)-1,len(ss)-1,k);self.xx=xx;self.ss=ss;self.s=ss[self.j]
    def coords(self,h,r):return np.column_stack([self.xx[self.i],self.s*r[self.i,(self.s>0).astype(int)],self.f*h[self.i,self.j]])
    def dry_area(self,h,r):
        ds=np.diff(np.where(self.ss<0,self.ss*r[:,:1],self.ss*r[:,1:]),axis=1);d=(h==0);u=d[:-1,:-1]&d[1:,1:]
        return float(np.sum(np.diff(self.xx)[:,None]*.5*u*(d[:-1,1:]*ds[:-1]+d[1:,:-1]*ds[1:])))
def start(factor):
    z=np.load(ARC/'direct_fine_combined.npz');ns,ms,k=map(int,z['grid'][:3]);x0=np.linspace(-1,1,ns+1);s0=np.linspace(-1,1,ms+1)
    x=split(x0,{0,ns-1},factor);s=split(s0,{0,1,ms-2,ms-1},factor);L=Grid(x,s,k)
    u=z['geom'][np.isclose(z['shape_times'],7)][0];nr=(ns+1)*(ms+1);h0=u[:nr].reshape(ns+1,ms+1);r0,e0=u[nr:].reshape(2,ns+1,2)
    h=RegularGridInterpolator((x0,s0),h0)(np.stack(np.meshgrid(x,s,indexing='ij'),-1))
    inter=lambda v,ax:np.column_stack([np.interp(x,ax,side) for side in v.T])
    zrow=z['trace'][np.isclose(z['trace'][:,0],7)][0];v=zrow[5:7]
    H,R,*_=get(ARC,2);rr=inter(R,np.linspace(-1,1,len(R)))
    return L,h,inter(r0,x0),inter(e0,x0),1.5-rr,v
class Geometry:
    def __init__(self,W,h,r):
        self.W=W;L=W.layout;t=W.t;N=W.N
        self.x=x=L.coords(h,r)[W.old];self.v=v=x[t];d=v[:,1:]-v[:,:1]
        self.vol=vol=np.linalg.det(d)*W.sign/6
        if min(vol)<=0:raise ValueError('inverted tetrahedron')
        self.g=g=np.linalg.inv(d).transpose(0,2,1);self.g=g=np.concatenate([-g.sum(1,keepdims=True),g],axis=1)
        self.ii=ii=L.i[W.old];self.sl=sl=ii[t].min(1);hi=(ii[t]!=sl[:,None]);b=hi.sum(1);lo=4-b
        self.partial=np.array([0,.875,.5,.125])[b];self.slabv=np.bincount(sl,vol,minlength=L.n)
        self.cutv=np.cumsum(np.r_[0,self.slabv[:-1]])+np.bincount(sl,vol*self.partial,minlength=L.n)
        self.stores=np.r_[self.slabv[:L.n//2].sum(),self.slabv[L.n//2:].sum()]
        self.cutarea=ca=vol*np.array([0,.75,1.5,.75])[b]/np.diff(L.xx)[sl]
        lw=np.where(hi,.5/b[:,None],.5/lo[:,None]);self.cutw=coo_matrix(((ca[:,None]*lw).ravel(),(np.repeat(sl,4),t.ravel())),shape=(L.n,N)).tocsr()
        # E[256 prod(lambda)] under uniform plane area; halves are simplices.
        from math import factorial
        self.bavg=np.array([0]+[16*factorial(x-1)/factorial(2*x-1)*factorial(3-x)/factorial(7-2*x) for x in (1,2,3)])[b]
        self.bubble_scale=(256*6/5040)/(MU*256**2*24/362880*(g*g).sum((1,2)))
        ports=[]
        for face in W.faces:
            v=x[face];area=np.abs((v[:,1,1]-v[:,0,1])*(v[:,2,2]-v[:,0,2])-(v[:,1,2]-v[:,0,2])*(v[:,2,1]-v[:,0,1]))/2
            ports.append(np.bincount(face.ravel(),np.repeat(area/3,3),minlength=N))
        self.ports=np.array(ports);self.sh=.75*self.ports[[0,-1]].sum(1);self.stores+=self.sh
        self.dx=d[:,:,0]
        self.rows=[];ncomp=W.nc
        for cc in range(ncomp):
            avail=np.unique(sl[W.comp==cc]);self.rows.extend((cc,j) for j in avail[:-1]) # last region independent via constant-pressure equation
        self.take=np.zeros((ncomp,L.n),int)-1
        for a,(cc,j) in enumerate(self.rows):self.take[cc,j]=a
        self.ix=ix=self.take[W.comp,sl];ok=ix>=0;nr=len(self.rows)
        blocks=[coo_matrix(((-vol[ok,None]*g[ok,:,j]).ravel(),(np.repeat(ix[ok],4),t[ok].ravel())),shape=(nr,N)).tocsr() for j in range(3)]
        self.B=hstack([*blocks,csc_matrix((nr,N))],format='csc')
    def cuts(self,u):
        W=self.W;N=W.N;p=u[3*N:4*N]
        bub=-self.bubble_scale*(p[W.t]*self.g[:,:,0]).sum(1)
        return self.cutw@u[:N]+np.bincount(self.sl,self.cutarea*self.bavg*bub,minlength=W.layout.n)
    def correction(self,vv,dt):
        W=self.W;L=W.layout;n=L.n;g=np.zeros((n+1,L.m+1));g[:,1:-1]=vv[:L.nh].reshape(n+1,-1);rr=vv[L.nh:].reshape(n+1,2)
        ids=W.old;ii=L.i[ids];jj=L.j[ids];ss=L.s[ids]
        y=(ss*rr[ii,(ss>0).astype(int)])[W.t];z=(L.f[ids]*g[ii,jj])[W.t];dy=y[:,1:]-y[:,:1];dz=z[:,1:]-z[:,:1]
        c=dt*(self.dx*np.cross(dy,dz)).sum(1)*W.sign/6
        return c
def probe(G,M):
    W=G.W;N=W.N;B=G.B;nr=B.shape[0]
    A=bmat([[M,B.T],[B,None]],format='csc');free=np.r_[np.tile(~W.wall,3),np.ones(N+nr,bool)]
    for cc in W.floating:free[3*N+np.flatnonzero(W.vcomp==cc)[0]]=False
    rhs=np.zeros(A.shape[0]);rhs[:N]=(G.ports[0]+G.ports[-1])/2;u=np.zeros_like(rhs);u[free]=splu(A[free][:,free].tocsc()).solve(rhs[free]);return G.ports@u[:N],G.cuts(u)
class Wall:
    def __init__(self,L,h,r):
        self.L=L;x=L.xx;s=L.ss;wx=weights(x);wx[[0,-1]]+=.75;self.w=wx;ws=weights(s);self.ws=ws
        self.mass=(wx[:,None]*ws[None,1:-1]*.78).ravel();self.wr=np.repeat(wx,2)
        X=lap(x,wx);S=lap(s,ws).tocsr()[1:-1,1:-1].tocsc();I=eye(L.n+1);nh=L.nh
        self.kh=(.4*kron(X,eye(L.m-1))+1.25*kron(I,S)-40*eye(nh)).tocsc()
        self.kr=(.65*kron(X,eye(2))-64*eye(2*(L.n+1))).tocsc()
        self.K=block_diag([diags(self.mass)@self.kh,diags(self.wr)@self.kr],format='csc')
        self.drag=np.r_[24*self.mass,12*self.wr]
    def load(self,h,r,e,rest,V):
        L=self.L;w=self.w;ws=self.ws;s=L.ss
        pl,pr=.12*(V-6);dh=(self.kh@h[:,1:-1].ravel()-6).reshape(L.n+1,-1)
        dr=(self.kr@r.ravel()).reshape(L.n+1,2)+32*.78+32*(e-rest);de=(-32*(e-r-rest)-32*(e-1.5))/12
        for i,p in ((0,pl),(-1,pr)):
            rr=np.where(s<0,r[i,0],r[i,1]);rr[L.m//2]=r[i].mean()
            dh[i]+=.75/w[i]*p*rr[1:-1]/.78
            for j in range(2):
                ix=s<=0 if j==0 else s>=0
                dr[i,j]+=.75/w[i]*p*np.trapezoid(h[i,ix],s[ix])
        return pl,pr,np.r_[self.mass*dh.ravel(),self.wr*dr.ravel()],de
def step(G,M,wall,h,r,e,rest,V,dt):
    W=G.W;L=W.layout;N=W.N;nf=W.nf;ns=L.ns;nh=L.nh;T=W.T;B=G.B@T;nr=B.shape[0]
    pl,pr,mech,de=wall.load(h,r,e,rest,V);f=np.zeros(4*N);f[:N]=pl*G.ports[0]-pr*G.ports[-1]
    base=T.T@f;base[nf:nf+ns]+=mech;base=np.r_[base,np.zeros(nr)]
    D=diags(wall.drag)-dt*wall.K
    A=bmat([[T.T@(M@T)+block_diag([csc_matrix((nf,nf)),D,csc_matrix((N,N))]),B.T],[B,None]],format='csc')
    g=h[:,1:-1].ravel();sticky=g==0;act=sticky.copy();ids=nf+np.arange(nh)
    rhs=base.copy();cur=np.zeros(len(G.vol));factor=None;factors=0
    for it in range(60):
        if factor is None:
            free=np.ones(len(rhs),bool);free[ids[act]]=False
            v=np.zeros(len(rhs));v[ids[act]]=-g[act]/dt
            adj=A@v;factor=splu(A[free][:,free].tocsc());factors+=1
        v[free]=factor.solve((rhs-adj)[free]);vv=v[nf:nf+ns]
        new=(~act)&(g+dt*vv[:nh]<=0)
        if new.any():act|=new;factor=None;continue
        rec=(A@v-rhs)[ids];bad=act&~sticky&(rec < -1e-9)
        if bad.any():act[bad]=False;factor=None;continue
        c=G.correction(vv,dt);err=np.linalg.norm(c-cur,1)*dt
        if err<2e-12 and np.isfinite(v).all():break
        cur=c;rhs=base.copy()
        rhs[nf+ns:nf+ns+N]+=np.bincount(W.t.ravel(),np.repeat(c/4,4),minlength=N)
        if nr:rhs[-nr:]+=np.bincount(G.ix[G.ix>=0],c[G.ix>=0],minlength=nr)
    else:raise ArithmeticError('finite-sweep/contact iteration did not converge')
    u=T@v[:T.shape[1]];hh=h.copy();ng=g+dt*vv[:nh];ng[act]=0;hh[:,1:-1]=ng.reshape(L.n+1,-1);rr=r+dt*vv[nh:].reshape(r.shape)
    if np.min(hh)<0 or np.min(rr)<=0:raise ValueError('mesh overlap')
    residual=A@v-rhs;residual[ids[act]]=0
    return hh,rr,e+dt*de,G.ports@u[:N],G.cuts(u),err,(it+1,factors,max(abs(residual)),np.min(rec[act&~sticky],initial=0.)),c
