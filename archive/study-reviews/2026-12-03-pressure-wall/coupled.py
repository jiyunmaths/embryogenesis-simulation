from shared import *
from sections import sectional,edges,tri
from numba import njit
from time import monotonic
R0=.78;ETA=24.;DR=12.;KR=32.;T=.65
ARMS=[('prescribed',False,False,.12,1.),('pressure',True,False,.12,1.),
      ('exterior',False,True,.12,1.),('combined',True,True,.12,1.),
      ('stiffer_chamber',True,True,4.,1.),('equal_head',True,True,.12,0.)]
LEVELS=[('coarse',8,.004),('middle',16,.002),('fine',32,.001),('clock',32,.0005)]
@njit(cache=False)
def area(h,r):
    n=len(h)-1;m=h.shape[1]-1;ds=2/m;a=np.zeros(n+1)
    for i in range(n+1):
        for j in range(m):a[i]+=(h[i,j]+h[i,j+1])*ds/2*r[i,int(j>=m//2)]
    return a
@njit(cache=False)
def step_profile(h0,hp,r0,rp,p):
    n=len(p)-1;m=h0.shape[1]-1;ds=2/m;a=np.zeros(n+1);der=a.copy()
    u=np.maximum(0.,h0+hp*p.reshape((-1,1)));r=r0+rp*p.reshape((-1,1))
    for i in range(n+1):
        for j in range(m):
            k=int(j>=m//2);sumh=(u[i,j]+u[i,j+1])*ds/2;a[i]+=sumh*r[i,k]
            der[i]+=rp[i,k]*sumh+r[i,k]*ds/2*((hp[i,j] if u[i,j]>0 else 0.)+(hp[i,j+1] if u[i,j+1]>0 else 0.))
    return u,r,a,der
@njit(cache=False)
def advance(h,r,X,dt,coupled,exterior,Kc,head):
    n=len(r)-1;m=h.shape[1]-1;dx=2/n;ds=2/m
    w=np.full(n+1,dx);w[0]=w[-1]=dx/2+.75
    e=np.full_like(r,1.5);rest=e-r
    F=np.empty_like(h)
    for i in range(n+1):
        for j in range(m+1):F[i,j]=(1+.17*np.cos(np.pi*(-1+i*dx)))*(1+.24*(-1+j*ds))
    A=area(h,r);k=n//2;storeL=w[:k]@A[:k]+w[k]*A[k]/2;storeR=w[k+1:]@A[k+1:]+w[k]*A[k]/2
    V=np.array([6-X-storeL,6+X-storeR]);initialV=V.copy();X0=X
    nt=round(5.5/dt);out=np.zeros((nt+1,21));event=0
    # t, margin, min V, peak h, net transfer since release, L,R, stored, pmean,
    # qL,qR,qmid, total budget, local conservation, min G, dissipation, max residual,
    # exterior displacement, left/right max rims, integrated viscous dissipation.
    out[0,:8]=np.array([2.,(e-r).min(),V.min(),h.max(),0.,V[0],V[1],w@A])
    out[0,18:20]=np.array([r[:,0].max(),r[:,1].max()])
    hist_h=[h.copy()];hist_r=[r.copy()];hist_e=[e.copy()];ts=[2.]
    p=np.full(n+1,24.);nn=0;accD=0.
    for it in range(nt):
        time=2+it*dt;P=24. if time+.5*dt<7 else 0.;H=head if P>0 else 0.
        # Longitudinal water exchange and opening-storage pressure.
        gg,oldA=sectional(h,r);g=edges(gg,dx)
        if np.min(g)<=0: event=3;break
        h0=h.copy();hp=np.zeros_like(h);r0=r.copy();rp=np.zeros_like(r);en=e.copy()
        for i in range(n+1):
            for j in range(m+1):
                if j==0 or j==m:continue
                s=int(j>m//2);rad=r[i,s] if j!=m//2 else r[i].mean()
                lx=((h[i-1,j]-h[i,j] if i>0 else 0.)+(h[i+1,j]-h[i,j] if i<n else 0.))/(dx*w[i])
                ext=P*(F[i,j]-1) if coupled else P*F[i,j]
                h0[i,j]+=dt/ETA*(rad/R0*ext-6.-40*h[i,j]+.4*lx+1.25*(h[i,j-1]+h[i,j+1]-2*h[i,j])/ds**2)
                if coupled:hp[i,j]=dt/ETA*rad/R0
            for s in range(2):
                f=0.;avg=0.
                for j in range(s*(m//2),(s+1)*(m//2)+1):
                    weight=(ds/2 if j==s*(m//2) or j==(s+1)*(m//2) else ds)
                    f+=weight*(F[i,j]-(1. if coupled else 0.))*h[i,j];avg+=weight*h[i,j]
                lx=((r[i-1,s]-r[i,s] if i>0 else 0.)+(r[i+1,s]-r[i,s] if i<n else 0.))/(dx*w[i])
                # Finite ligament and an exterior attached to an elastic bed.
                dl=(e[i,s]-r[i,s])-rest[i,s]; ligament=KR*dl if exterior else 0.
                en[i,s]+=dt/DR*(-ligament-KR*(e[i,s]-1.5))
                r0[i,s]+=dt/DR*(P*f-KR*(r[i,s]-R0)+T*lx+ligament)
                if coupled:rp[i,s]=dt/DR*avg
        p[0]=P+H/2+Kc*(V[0]-6);p[n]=P-H/2+Kc*(V[1]-6)
        ok=False;err=1e9
        for itn in range(18):
            u,rn,an,der=step_profile(h0,hp,r0,rp,p)
            flux=g*(p[:-1]-p[1:]);errvec=w*(an-A)/dt
            resid=errvec[1:-1]-flux[:-1]+flux[1:];err=np.max(np.abs(resid))
            if err<2e-10:ok=True; break
            dd=g[:-1]+g[1:]+w[1:-1]*der[1:-1]/dt
            ll=np.zeros(n-1);uu=ll.copy();ll[1:]=-g[1:-1];uu[:-1]=-g[1:-1]
            dp=tri(ll,dd,uu,-resid);p[1:-1]+=dp
        if not ok:event=4;break
        qL=flux[0]+errvec[0];qR=flux[-1]-errvec[-1];qm=.5*(flux[k-1]+flux[k])
        V[0]-=dt*qL; V[1]+=dt*qR;X+=dt*qm
        storeL=w[:k]@an[:k]+w[k]*an[k]/2;storeR=w[k+1:]@an[k+1:]+w[k]*an[k]/2
        local=max(abs(V[0]+X+storeL-6),abs(V[1]-X+storeR-6))
        D=g@((np.diff(p))**2);accD+=D*dt
        nn+=1;out[nn]=np.array([time+dt,(en-rn).min(),V.min(),u.max(),X-X0,V[0],V[1],w@an,
            (w*an)@p/max(w@an,1e-300),qL,qR,qm,abs(V.sum()+w@an-12)/12,local/6,g.min(),D,err,
            np.max(np.abs(en-1.5)),rn[:,0].max(),rn[:,1].max(),accD])
        if np.min(en-rn)<=0:event=1
        elif V.min()<=0:event=2
        elif an.min()<=0:event=3
        if abs((time+dt)*2-round((time+dt)*2))<1e-9 or event:
            hist_h.append(u.copy());hist_r.append(rn.copy());hist_e.append(en.copy());ts.append(time+dt)
        h=u;r=rn;e=en;A=an
        if event:break
    return out[:nn+1],event,hist_h,hist_r,hist_e,ts
def main(S):
    lock(S,'coupling',['coupled.py','sections.py'],[S/'input.npz'])
    H,R,*_=get(S,2)
    x2=float(np.load(S/'input.npz')['X2']);start=monotonic()
    for lev,n,dt in LEVELS:
        for arm,cp,ex,Kc,head in ARMS:
            h,r=interp(H,R,n,2*n)
            a,event,hs,rs,es,t=advance(h,r,x2,dt,cp,ex,Kc,head)
            np.savez_compressed(S/f'{lev}_{arm}.npz',trace=a,event=event,shape_times=t,walls=np.array(hs),rims=np.array(rs),exterior=np.array(es))
            print(lev,arm,event,a[-1,0],round(monotonic()-start,1),flush=True)
if __name__=='__main__':main(Path(sys.argv[1]))
