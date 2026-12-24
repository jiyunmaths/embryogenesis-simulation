"""3D body-fitted tetrahedral MINI Stokes FEM; bubble velocities condensed exactly."""
from shared import *
from scipy.sparse import coo_matrix,bmat,block_diag
from scipy.sparse.linalg import splu
from time import monotonic
MU=.02
def mesh(h,r,hd,rd,n,m,k,ellipse=False):
    h,r=interp(h,r,n,m);hd,rd=interp(hd,rd,n,m)
    s=np.linspace(-1,1,m+1)
    if ellipse:
        s=np.sin(s*np.pi/2);h[:]=.44*np.sqrt(np.maximum(0,1-s*s));r[:]=.85
    assert np.min(h[:,1:-1])>0
    ids=[];ss=[];yy=[];wall=[]
    for j in range(m+1):
        b=[0.] if j in (0,m) else np.linspace(-.5,.5,k+1)
        ids.append(np.arange(len(ss),len(ss)+len(b)));ss.extend([j]*len(b));yy.extend(b)
        wall.extend([q in (0,len(b)-1) for q in range(len(b))])
    ids0=[]
    for l,u in zip(ids,ids[1:]):
        if len(l)==1:ids0.extend((l[0],j,j+1) for j in u[:-1])
        elif len(u)==1:ids0.extend((i,u[0],i+1) for i in l[:-1])
        else:
            for i,j in zip(l[:-1],u[:-1]):ids0.extend([(i,j,j+1),(i,i+1,j+1)])
    tr=np.sort(np.array(ids0),axis=1); a,b,c=tr.T;nv=len(ss)
    prism=np.concatenate([np.c_[a,b,c,c+nv],np.c_[a,b,b+nv,c+nv],np.c_[a,a+nv,b+nv,c+nv]])
    tet=np.concatenate([prism+i*nv for i in range(n)])
    sj=np.array(ss);frac=np.array(yy);side=(s[sj]>0).astype(int)
    z=s[sj]*r[:,side];y=h[:,sj]*frac
    xyz=np.stack(np.broadcast_arrays(np.linspace(-1,1,n+1)[:,None],z,y),axis=-1).reshape(-1,3)
    vel=np.stack(np.broadcast_arrays(np.zeros((n+1,1)),s[sj]*rd[:,side],hd[:,sj]*frac),axis=-1).reshape(-1,3)
    return xyz,tet,tr,nv,np.tile(wall,n+1),vel
def assemble(x,t,mu):
    p=x[t];d=p[:,1:]-p[:,:1];vol=abs(np.linalg.det(d))/6
    assert vol.min()>0
    g=np.linalg.inv(d).transpose(0,2,1);g=np.concatenate([-g.sum(axis=1,keepdims=True),g],axis=1);dot=g@g.transpose(0,2,1)
    # grad(lambda_j) given by column j of inverse of the row-edge matrix.
    n=len(x);rr=np.broadcast_to(t[:,:,None],dot.shape).ravel();cc=np.broadcast_to(t[:,None,:],dot.shape).ravel()
    def M(vals):return coo_matrix((np.broadcast_to(vals,dot.shape).ravel(),(rr,cc)),shape=(n,n)).tocsr()
    K=M(mu*vol[:,None,None]*dot);Bd=[M(-vol[:,None,None]*g[:,None,:,j]/4) for j in range(3)]
    bub=256*6/5040;kb=mu*256**2*24/362880*vol*np.trace(dot,axis1=1,axis2=2)
    S=M(((vol*bub)**2/kb)[:,None,None]*dot)
    mat=bmat([[K,None,None,Bd[0].T],[None,K,None,Bd[1].T],[None,None,K,Bd[2].T],[*Bd,-S]],format='csc')
    return mat,vol
def solve(data,lv,ellipse=False):
    n,m,k=lv;x,t,tr,nv,wall,vw=mesh(*data,n,m,k,ellipse)
    N=len(x);M,vol=assemble(x,t,MU);free=np.r_[np.tile(~wall,3),np.ones(N,bool)]
    def port(i):
        it=tr+i*nv;q=x[it];a=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)/2
        return np.bincount(it.ravel(),np.repeat(a/3,3),minlength=N)
    L,R,C=port(0),port(n),port(n//2)
    fr=np.zeros((4*N,3)); fr[:N,0]=(L+R)/2 # pL=+.5, pR=-.5, both forces point right
    fr[:N,2]=L-R # equal unit pressure
    u=np.zeros_like(fr);bound=np.flatnonzero(np.tile(wall,3));u[bound,1]=vw.T.flatten()[bound]
    lu=splu(M[free][:,free],permc_spec='COLAMD')
    u[free]=lu.solve((fr-M@u)[free])
    # Neck volume rate from material mesh divergence; independent of flow.
    jac=x[t[:,1:]]-x[t[:,:1]];dj=vw[t[:,1:]]-vw[t[:,:1]]
    dV=float(vol@np.trace(np.linalg.solve(jac,dj),axis1=1,axis2=2))
    def summarize(sol,drive,vscale,uniform=0.):
        ax=sol[:N];p=sol[3*N:];f=np.zeros(4*N);f[:N]=L*(uniform+drive/2)-R*(uniform-drive/2)
        react=M@sol-f;wallwork=sol[bound]@react[bound];portwork=f@sol
        flux=np.array([L@ax,C@ax,R@ax]);res=flux[0]-flux[2]-vscale*dV
        return dict(flow=flux,mean_p=(vol@p[t].mean(axis=1))/vol.sum(),min_p=p.min(),max_p=p.max(),dvolume=vscale*dV,
          balance=res,port_work=portwork,wall_work=wallwork,power_in=portwork+wallwork)
    return dict(n=n,m=m,k=k,cells=len(t),points=N,volume=vol.sum(),static=summarize(u[:,0],1,0),
      moving=summarize(u[:,1],0,1),combined=summarize(u[:,0]+u[:,1],1,1),equal=summarize(u[:,2],0,0,1))
def main(S):
    lock(S,'stokes',['stokes.py'],[S/'input.npz'])
    res={};start=monotonic()
    for lv in [(6,12,4),(10,20,6),(14,28,8)]:
        for key,tt in [('duct',2),('opening',2),('loaded',7),('release',7.05)]:
            d=list(get(S,tt)); 
            if key in ('duct','loaded'):d[2]=0*d[2];d[3]=0*d[3]
            res[f'{key}_{lv[0]}']=solve(d,lv,key=='duct')
            print(key,lv,round(monotonic()-start,1),flush=True)
        if lv[0]==14:
            for key,tt in [('opening',2),('release',7.05)]:
                res[f'{key}_clock']=solve(get(S,tt,.005),lv)
        put(S/'stokes.json',res)
if __name__=='__main__':main(Path(sys.argv[1]))
