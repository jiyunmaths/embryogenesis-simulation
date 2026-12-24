"""Free-body isotropic eigenstrain on a uniformly refined tetrahedral envelope."""
import numpy as np
from scipy.linalg import qr
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist

def mesh(vertices,level):
    x=np.vstack((vertices,vertices.mean(axis=0)))
    t=np.column_stack((np.full(len(ConvexHull(vertices).simplices),len(vertices)),ConvexHull(vertices).simplices))
    for _ in range(level):
        a,b,c,d=t.T
        edges=np.stack([t[:,ij] for ij in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))],axis=1)
        unique,ind=np.unique(np.sort(edges,axis=2).reshape(-1,2),axis=0,return_inverse=True)
        ab,ac,ad,bc,bd,cd=ind.reshape(-1,6).T+len(x)
        x=np.vstack((x,x[unique].mean(axis=1)))
        # Four corners and four tets sharing the ab--cd octahedron diagonal.
        t=np.vstack([np.column_stack(i) for i in ((a,ab,ac,ad),(b,ab,bc,bd),(c,ac,bc,cd),(d,ad,bd,cd),
                                                   (ab,cd,ac,ad),(ab,cd,ad,bd),(ab,cd,bd,bc),(ab,cd,bc,ac))])
    return x,t

def determinants(v):return np.linalg.det(v[:,1:]-v[:,0:1])

def axis(v,vol):
    # Exact uniform tetrahedral zeroth, first and centered second moments.
    w=vol/vol.sum();cen=w@v.mean(axis=1);y=v-cen
    a=y.sum(axis=1)
    C=(np.einsum('e,ei,ej->ij',w,a,a)+np.einsum('e,eni,enj->ij',w,y,y))/20
    ev=np.linalg.eigvalsh(C);return float(np.sqrt(ev[-1]/ev[0]))

class Elastic:
    def __init__(self,verts,positions,level):
        x,t=mesh(verts,level);self.x,self.t=x,t
        v=x[t];det=determinants(v);self.det=det
        self.vol=w=abs(det)/6
        assert np.all(w>0) and abs(w.sum()/ConvexHull(verts).volume-1)<1e-8
        self.base=axis(v,w)
        g=np.linalg.inv(v[:,1:]-v[:,0:1]).transpose(0,2,1)
        self.g=g=np.concatenate((-g.sum(axis=1,keepdims=True),g),axis=1)
        nu=1/3;mu=1/(2*(1+nu));lam=nu/((1+nu)*(1-2*nu))
        self.bulk=lam+2*mu/3; dof=(t[:,:,None]*3+np.arange(3)).reshape(-1,12)
        K=(lam*np.einsum('eia,ejb->eiajb',g,g)+mu*np.einsum('eib,eja->eiajb',g,g)
            +mu*np.einsum('eij,ab->eiajb',g@g.transpose(0,2,1),np.eye(3)))*w[:,None,None,None,None]
        M=coo_matrix((K.ravel(),(np.broadcast_to(dof[:,:,None],(len(w),12,12)).ravel(),
                                      np.broadcast_to(dof[:,None,:],(len(w),12,12)).ravel())),shape=(x.size,x.size)).tocsc()
        # Eliminate six rigid modes only. Remove any rigid component from the returned displacements.
        rigid=np.concatenate((np.tile(np.eye(3),(len(x),1,1)),np.cross(x[:,None,:],np.eye(3)).transpose(0,2,1)),axis=2).reshape(-1,6)
        free=np.ones(x.size,bool);free[qr(rigid.T,pivoting=True,mode='economic')[2][:6]]=False
        self.rigid=rigid; self.free=free;self.solver=splu(M[free][:,free])
        self.rigid_resid=np.linalg.norm(M@rigid,ord=np.inf)/max(1,np.linalg.norm(M.data,np.inf))
        self.dof=dof
        kernel=np.exp(-cdist(v.mean(axis=1),positions,metric='sqeuclidean')/(2*.25**2))
        self.kernel=kernel/(w@kernel)[None,:]
        assert np.allclose(w@self.kernel,1,atol=1e-11)
    def solve(self,e):
        w=self.vol;g=self.g
        f=np.bincount(self.dof.ravel(),(self.bulk*(w*e)[:,None,None]*g).ravel(),minlength=self.x.size)
        u=np.zeros_like(f);u[self.free]=self.solver.solve(f[self.free])
        u=(u-self.rigid@np.linalg.lstsq(self.rigid,u,rcond=None)[0]).reshape(-1,3)
        grad=np.einsum('eia,eib->eab',u[self.t],g)
        eps=(grad+grad.transpose(0,2,1))*.5
        residual=abs(w@(np.trace(eps,axis1=1,axis2=2)-e))/w.sum()
        return u,float(np.linalg.norm(eps,axis=(1,2)).max()),float(residual)
    def read(self,u,strain,budget):
        v=(self.x+u)[self.t];ratio=determinants(v)/self.det
        return dict(axis_change=axis(v,self.vol*ratio)-self.base if np.all(ratio>0) else None,
                    peak_strain=strain,water_error=budget,min_jacobian=float(min(ratio)))
    def response(self,dv,start):
        # Map initial water to 1% of the measured reference envelope.
        e=self.kernel@dv*(.01*self.vol.sum()/start)
        u,strain,err=self.solve(e)
        row=self.read(u,strain,err);gain=dv.sum()/start
        if gain>1e-9:row['per_one_percent']=self.read(u/gain,strain/gain,err/gain)
        else:row['per_one_percent']=None
        return row
    def patch(self):
        u,s,b=self.solve(np.full(len(self.vol),.03));measure=self.read(u,s,b)
        exact=(self.x-self.x.mean(axis=0))*.01
        diff=(u-exact).ravel(); residual=diff-self.rigid@np.linalg.lstsq(self.rigid,diff,rcond=None)[0]
        assert np.max(np.abs(residual))<1e-7 and abs(measure['axis_change'])<1e-7 and b<1e-7 and self.rigid_resid<1e-7
        return dict(max_affine_error=float(np.max(abs(residual))),rigid_residual=self.rigid_resid,axis_ratio=self.base,tets=len(self.t))
