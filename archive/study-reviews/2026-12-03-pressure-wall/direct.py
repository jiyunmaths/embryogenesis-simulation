"""Instantaneous 3D no-slip Stokes and overdamped mobile walls solved in one linear system."""
from shared import *
from stokes import mesh,assemble,MU
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic
R0=.78
def mapping(n,m,k,N,wall):
    free=np.flatnonzero(~np.tile(wall,3));nf=len(free);nh=(n+1)*(m-1);ns=nh+2*(n+1)
    I=list(free);J=list(range(nf));val=[1.]*nf
    index=0
    for i in range(n+1):
        for j,s in enumerate(np.linspace(-1,1,m+1)):
            ys=[0] if j in (0,m) else np.linspace(-.5,.5,k+1)
            for b,y in enumerate(ys):
                if b in (0,len(ys)-1):
                    if 0<j<m:
                        I.append(2*N+index);J.append(nf+i*(m-1)+j-1);val.append(y)
                    if s!=0:
                        I.append(N+index);J.append(nf+nh+2*i+int(s>0));val.append(s)
                index+=1
    assert index==N
    I.extend(range(3*N,4*N));J.extend(range(nf+ns,nf+ns+N));val.extend([1.]*N)
    return coo_matrix((val,(I,J)),shape=(4*N,nf+ns+N)).tocsc(),nf,nh,ns
def metrics(x,t,tr,nv,n):
    # Prism construction has the same count of tetrahedra in each axial interval.
    vert=x[t];d=np.abs(np.linalg.det(vert[:,1:]-vert[:,:1]))/6
    sides=d.reshape(n,-1).sum(axis=1).reshape(2,-1).sum(axis=1);ports=[]
    for i in [0,n//2,n]:
        it=tr+i*nv;q=x[it];a=np.linalg.norm(np.cross(q[:,1]-q[:,0],q[:,2]-q[:,0]),axis=1)/2
        ports.append(np.bincount(it.ravel(),np.repeat(a/3,3),minlength=len(x)))
    sh=.75*np.array([ports[0].sum(),ports[-1].sum()])
    return sides+sh,ports,sh,d
def drive(h,r,e,rest,w,P,ex):
    n,m=np.array(h.shape)-1;dx=2/n;ds=2/m
    x=np.linspace(-1,1,n+1)[:,None];s=np.linspace(-1,1,m+1)[None,:]
    F=(1+.17*np.cos(np.pi*x))*(1+.24*s)-1
    rad=np.where(s<0,r[:,:1],r[:,1:]);rad[:,m//2]=r.mean(axis=1)
    def lap(a):
        v=np.diff(a,axis=0)/dx
        return np.diff(np.pad(v,((1,1),(0,0))),axis=0)/w[:,None]
    dh=rad/R0*P*F-6-40*h+.4*lap(h)
    dh[:,1:-1]+=1.25*np.diff(h,n=2,axis=1)/ds**2
    dr=np.stack([np.trapezoid((P*F*h)[:,j*m//2:j*m//2+m//2+1],dx=ds,axis=1) for j in range(2)],axis=1)
    force=32*(e-r-rest) if ex else np.zeros_like(r)
    dr+=-32*(r-R0)+.65*lap(r)+force
    return dh,dr,(-force-32*(e-1.5))/12
def worker(args):
    S,lab,n,m,k,dt,ex=args
    H,R,*_=get(S,2);h,r=interp(H,R,n,m);X0=float(np.load(S/'input.npz')['X2'])
    e=np.full_like(r,1.5);rest=e-r;dx=2/n;ds=2/m;w=np.full(n+1,dx);w[[0,-1]]=dx/2+.75
    grid=lambda h,r:mesh(h,r,np.zeros_like(h),np.zeros_like(r),n,m,k)
    x,t,tr,nv,wall,_=grid(h,r);N=len(x);T,nf,nh,ns=mapping(n,m,k,N,wall)
    mass_h=np.broadcast_to(w[:,None]*ds*R0,h[:,1:-1].shape)
    drag=np.r_[(24*mass_h).ravel(),np.broadcast_to(12*w[:,None],r.shape).ravel()]
    damp=diags(np.r_[np.zeros(nf),drag,np.zeros(N)],format='csc')
    stores,ports,sh,vol=metrics(x,t,tr,nv,n);ini_sh=sh.copy()
    V0=np.array([6-X0,6+X0])-stores;V=V0.copy();Y=0.;endflow=np.zeros(2);integD=0.;max_pow_res=0.
    rows=[[2.,(e-r).min(),V.min(),h.max(),Y,*V,stores.sum(),0.,0.,0.,0.,0.,0.,0.,0.,0.]]
    event=0;geom=[np.r_[h.flatten(),r.flatten(),e.flatten()]];st=[2.]
    for it in range(round(5.5/dt)):
        ts=2+it*dt;P=24. if ts+dt/2<7 else 0.;head=float(P>0)
        pl,pr=P+np.array([head/2,-head/2])+.12*(V-6)
        M,vol=assemble(x,t,MU)
        f=np.zeros(4*N);f[:N]=ports[0]*pl-ports[2]*pr
        dh,dr,de=drive(h,r,e,rest,w,P,ex)
        # Pressure acting on the deforming shoulders, which lie beyond the two Stokes ports.
        for i,pp in ((0,pl),(-1,pr)):
            rr=np.r_[np.full(m//2,r[i,0]),[r[i].mean()],np.full(m//2,r[i,1])]
            dh[i]+=.75/w[i]*pp*rr/R0
            for j in range(2):dr[i,j]+=.75/w[i]*pp*np.trapezoid(h[i,j*m//2:j*m//2+m//2+1],dx=ds)
        mech=np.r_[(mass_h*dh[:,1:-1]).ravel(),(w[:,None]*dr).ravel()]
        rhs=T.T@f;rhs[nf:nf+ns]+=mech
        lhs=(T.T@(M@T)+damp).tocsc()
        v=splu(lhs,permc_spec='COLAMD').solve(rhs)
        u=T@v;vv=v[nf:nf+ns];p=u[3*N:];uv=u[:3*N]
        fluidD=uv@(M[:3*N,:3*N]@uv)-p@(M[3*N:,3*N:]@p)
        work=f@u+mech@vv;res=abs(work-fluidD-(drag*vv)@vv)/max(1,abs(work),fluidD)
        max_pow_res=max(max_pow_res,res);integD+=fluidD*dt
        dh=vv[:nh].reshape(n+1,m-1);dr=vv[nh:].reshape(n+1,2)
        unew=h.copy();unew[:,1:-1]+=dt*dh;rnew=r+dt*dr;enew=e+dt*de
        if unew[:,1:-1].min()<=0 or rnew.min()<=0:
            event=3;break
        q=np.array(ports)@u[:N];endflow+=dt*q[[0,2]];Y+=dt*q[1];X=X0+Y
        x2,t2,tr2,nv2,w2,_=grid(unew,rnew);sn,ptn,shn,vn=metrics(x2,t2,tr2,nv2,n)
        V=np.array([6-X,6+X])-sn
        estimate=V0+np.array([-endflow[0],endflow[1]])-(shn-ini_sh)
        ce=np.max(abs(estimate-V))
        rows.append([ts+dt,(enew-rnew).min(),V.min(),unew.max(),Y,*V,sn.sum(),(vol@p[t].mean(axis=1))/sum(vol),
                     *q,abs(V.sum()+sn.sum()-12)/12,ce,fluidD,res,np.max(abs(enew-1.5))])
        if np.min(enew-rnew)<=0:event=1
        elif V.min()<=0:event=2
        if abs(2*(ts+dt)-round(2*(ts+dt)))<1e-9 or event:
            geom.append(np.r_[unew.flatten(),rnew.flatten(),enew.flatten()]);st.append(ts+dt)
        x=x2;ports=ptn;h=unew;r=rnew;e=enew
        if event:break
    path=S/f'direct_{lab}_{"combined" if ex else "pressure"}.npz'
    np.savez_compressed(path,trace=np.array(rows),geom=np.stack(geom),shape_times=st,event=event,max_power=max_pow_res,integrated_fluid_diss=integD,grid=[n,m,k,dt])
    return path.name,event,rows[-1][0]
def main(S):
    lock(S,'direct',['direct_protocol.md','direct.py','stokes.py'],[S/'input.npz'])
    grids=[('coarse',6,12,4,.025),('middle',10,20,6,.025),('clock',10,20,6,.0125),('fine',12,24,6,.025)]
    start=monotonic()
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs=[pool.submit(worker,(S,*lv,ex)) for lv in grids for ex in (False,True)]
        for j in as_completed(jobs):print(*j.result(),'elapsed',round(monotonic()-start,1),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
