from pathlib import Path
import sys,itertools
import numpy as np
def wedge_mesh(S,name):
    n,m,k=(10,12,6) if name=='wedge_fine' else (6,8,4);xs=np.linspace(-1,1,n+1);x,y,z=np.meshgrid(xs,np.linspace(-.65,.65,m+1),np.linspace(-1,1,k+1),indexing='ij')
    p=np.stack([x,y,z*(.2-.05*x)],-1).reshape(-1,3);ii=np.arange(len(p)).reshape(n+1,m+1,k+1)[:-1,:-1,:-1].ravel();d=np.array([(m+1)*(k+1),k+1,1])
    t=np.concatenate([(ii[:,None]+np.r_[0,np.cumsum(d[list(perm)])]) for perm in itertools.permutations(range(3))]);v=p[t];det=np.linalg.det(v[:,1:]-v[:,:1]);neg=det<0;t[neg]=t[neg][:,[1,0,2,3]]
    np.savez_compressed(S/(name+'_mesh.npz'),points=p,cells=t,xstations=xs,volume=np.sum(abs(det))/6,path=True,components=1)
def forcing(msh,v,n,dx,ds,mu):
    import ufl
    x,y,z=ufl.SpatialCoordinate(msh);b=.2-.05*x
    vx=.1/b*(1-(y/.65)**2)*(1-(z/b)**2)
    u=ufl.as_vector([vx,0,-.05*z/b*vx]);pressure=-x/2
    f=-mu*ufl.div(ufl.grad(u))+ufl.grad(pressure)
    tr=mu*ufl.dot(ufl.grad(u),n)-pressure*n
    return ufl.inner(f,v)*dx+ufl.inner(tr,v)*ds(1)+ufl.inner(tr,v)*ds(2)
if __name__=='__main__':
    for n in ['wedge_coarse','wedge_fine']:wedge_mesh(Path(sys.argv[1]),n)
