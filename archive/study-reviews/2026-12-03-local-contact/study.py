"""Restart supported, finite-inventory, monolithic 3D Stokes run with local sticking."""
import argparse,json,hashlib,traceback,sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from time import monotonic
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from contactmesh import Layout,Wet,assemble,drive,MU,OLD
from shared import get,interp
HERE=Path(__file__).resolve().parent
ARC=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressure-wall-v1')
labs=['coarse','middle','fine','clock']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=1,allow_nan=False,default=lambda x:x.tolist() if isinstance(x,np.ndarray) else x.item())+'\n')
def bound(A,b,ids,g,dt):
    lb=-g/dt;sticky=g==0
    act=sticky.copy()
    for it in range(40):
        a=ids[act];free=np.ones(len(b),bool);free[a]=False
        v=np.zeros(len(b));v[a]=lb[act]
        if len(a):
            v[free]=splu(A[free][:,free].tocsc()).solve((b-A@v)[free])
        else:v=splu(A).solve(b)
        viol=(~act)&((g+dt*v[ids])<=0)
        if np.any(viol):act|=viol;continue
        re=(A@v-b)[ids]
        drop=act&~sticky&(re < -1e-9)
        if np.any(drop):act[drop]=False;continue
        return v,act,re,it+1
    raise ArithmeticError('contact active set did not converge')
def worker(a):
    S,lab,tend=a
    z=np.load(ARC/f'direct_{lab}_combined.npz');n,m,k=map(int,z['grid'][:3]);dt=z['grid'][3]
    L=Layout(n,m,k);row=z['trace'][np.isclose(z['trace'][:,0],7)][0]
    u=z['geom'][np.isclose(z['shape_times'],7)][0];h=u[:(n+1)*(m+1)].reshape(n+1,m+1).copy()
    r,e=u[h.size:].reshape(2,n+1,2).copy()
    H,R,*_=get(ARC,2);rest=1.5-interp(H,R,n,m)[1]
    w=np.full(n+1,2/n);w[[0,-1]]=1/n+.75;ds=2/m
    mass=np.broadcast_to(w[:,None]*ds*.78,(n+1,m-1))
    drag=np.r_[24*mass.ravel(),np.repeat(12*w,2)]
    Y=0.;gross=0.;endflow=np.zeros(2);X0=float(np.load(ARC/'input.npz')['X2'])+row[4]
    wet=Wet(L,h);x,stores,ports,sh0,dv,area=wet.geom(h,r)
    V0=np.array([6-X0,6+X0])-stores;V=V0.copy()
    np.testing.assert_allclose(V0,row[5:7],rtol=0,atol=3e-12)
    rows=[];probes=[];geoms=[];times=[];t=7.;ce=wr=power=diss=ntens=tens=vre=0.;q=np.zeros(3)
    first=True;addev=False;reason='time limit';err=None;cross=0.;prev_dry=0
    def save():
        np.savez_compressed(S/(lab+'.tmp.npz'),trace=np.array(rows),probes=np.array(probes),shape_times=times,geom=np.array(geoms),grid=[n,m,k,dt])
        (S/(lab+'.tmp.npz')).replace(S/(lab+'.npz'))
    try:
      for step in range(round((tend-7)/dt)+1):
        t=round(7+step*dt,9);dry=np.count_nonzero(h[:,1:-1]==0);new=dry>prev_dry;prev_dry=dry
        x,stores,ports,sh,dv,area=wet.geom(h,r)
        M,_=assemble(x,wet.t,MU)
        # Compare the kept tetrahedra against the entire undeleted mesh at identical coordinates.
        if new or first:
            raw=L.coords(h,r)[L.t];vall=np.abs(np.linalg.det(raw[:,1:]-raw[:,:1])).sum()/6
            vre=max(vre,abs(vall-dv.sum()))
        clearance=(e-r).min();top=bool(wet.path)
        if clearance<=0:reason='exterior breach'
        elif min(V)<=0:reason='chamber depleted'
        elif not top:reason='disconnection'
        elif t==12 and not wet.path:reason='disconnection'
        stop=reason!='time limit' or t==tend
        da=L.dry_area(h,r)
        event=new and (not addev);addev|=bool(new)
        cadence=(10*t if t<=8 else 4*t)
        if abs(cadence-round(cadence))<1e-7 or event or stop or first:
            pr=wet.probe(M,ports);probes.append([t,*pr])
        if first or event or stop or abs(t-round(t))<1e-7 or abs(t-7.5)<1e-7:
            times.append(t);geoms.append(np.r_[h.ravel(),r.ravel(),e.ravel()])
        rows.append([t,clearance,*V,Y,gross,area.min(),h.max(),dry,da,int(top),*q,ce,wr,diss,power,ntens,tens,vre,wet.nc,area[n//2],*sh])
        if first or abs(2*t-round(2*t))<1e-7 or stop:save()
        if stop:break
        first=False;N=wet.N;nf=wet.nf;nh=L.nh;ns=L.ns;T=wet.T
        pl,pr=.12*(V-6)
        f=np.zeros(4*N);f[:N]=ports[0]*pl-ports[2]*pr
        dh,dr,de=drive(h,r,e,rest,w,0,True)
        for i,pp in ((0,pl),(-1,pr)):
            rr=np.r_[np.full(m//2,r[i,0]),r[i].mean(),np.full(m//2,r[i,1])]
            dh[i]+=.75/w[i]*pp*rr/.78
            for j in range(2):dr[i,j]+=.75/w[i]*pp*np.trapezoid(h[i,j*m//2:j*m//2+m//2+1],dx=ds)
        mech=np.r_[(mass*dh[:,1:-1]).ravel(),(w[:,None]*dr).ravel()]
        rhs=T.T@f;rhs[nf:nf+ns]+=mech
        A=(T.T@(M@T)+diags(np.r_[np.zeros(nf),drag,np.zeros(N)])).tocsc()
        g=h[:,1:-1].ravel();v,active,re,_=bound(A,rhs,nf+np.arange(nh),g,dt)
        vv=v[nf:nf+ns];u=T@v;p=u[3*N:];uv=u[:3*N]
        diss=uv@(M[:3*N,:3*N]@uv)-p@(M[3*N:,3*N:]@p)
        work=f@u+mech@vv+re[active]@vv[:nh][active]
        power=abs(work-diss-(drag*vv)@vv)/max(1,abs(work),abs(diss))
        if not np.isfinite(v).all() or not np.isfinite(power) or power>1e-6 or diss< -1e-10:
            raise ArithmeticError(f'unreliable solve, work residual {power}, dissipation {diss}')
        ten=np.maximum(0,-re[g==0]/mass.ravel()[g==0]);ntens=(ten>1e-8).sum();tens=ten.max(initial=0.)
        gn=g+dt*vv[:nh];gn[active]=0;hnew=h.copy();hnew[:,1:-1]=gn.reshape(n+1,m-1)
        rnew=r+dt*vv[nh:].reshape(n+1,2)
        if np.min(gn)<0 or np.min(rnew)<=0:raise ValueError('invalid mesh step')
        q=ports@u[:N]
        newwet=Wet(L,hnew) if np.any((g==0)!=(gn==0)) else wet
        if newwet.empty:raise ArithmeticError('entire wet mesh vanished in one step; terminal probe unavailable')
        _,sn,_,shn,_,_=newwet.geom(hnew,rnew)
        endflow+=dt*q[[0,2]];Y+=dt*q[1];gross+=dt*abs(q[1]);X=X0+Y
        V=np.array([6-X,6+X])-sn
        ce=np.max(abs(V0+[-endflow[0],endflow[1]]-(shn-sh0)-V))
        wr=abs(V.sum()+sn.sum()-12)/12
        if t+dt<=z['trace'][-1,0]+1e-8 and not np.any(active):
            ref=z['trace'][np.isclose(z['trace'][:,0],t+dt,rtol=0,atol=1e-8)][0]
            cross=max(cross,np.max(abs(np.r_[V,Y+row[4],q]-np.r_[ref[5:7],ref[4],ref[9:12]])))
        h,r,e,wet=hnew,rnew,e+dt*de,newwet
    except Exception:
        err=traceback.format_exc();reason='numerically censored'
    save();put(S/(lab+'.json'),dict(reason=reason,error=err,last_record=rows[-1][0] if rows else None,precontact_replay_max=cross))
    return lab,reason,(rows[-1][0] if rows else None),err
def main(S,tend=16):
    paths=[HERE/p for p in ['protocol.md','contactmesh.py','study.py','checks.py']]+[OLD/p for p in ['direct.py','stokes.py','shared.py']]+[ARC/p for p in ['input.npz']+[f'direct_{l}_combined.npz' for l in labs]]
    hashes={str(p):sha(p) for p in paths}
    upstream={line.split(maxsplit=1)[1].strip().lstrip('*'):line.split()[0] for line in (ARC/'SHA256SUMS').read_text().splitlines()}
    assert all(upstream.get(p.name,upstream.get('./'+p.name))==hashes[str(p)] for p in paths if p.parent==ARC)
    assert sha(HERE/'protocol.md')==sha(S/'protocol.md')
    rec=S/'receipt.json'
    if rec.exists():raise FileExistsError(rec)
    put(rec,dict(end=tend,files=hashes));t0=monotonic()
    with ProcessPoolExecutor(max_workers=4) as pool:
        for f in as_completed([pool.submit(worker,(S,l,tend)) for l in labs]):print(f.result(),'wall seconds',round(monotonic()-t0,1),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
