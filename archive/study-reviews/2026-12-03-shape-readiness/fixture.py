"""Supported two-chamber T junction. Physical coordinates in micrometres, Pa and seconds."""
from common import *
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.integrate import solve_ivp
from embryo.vertex_doublet import _closed_oriented,signed_volume_gradient
import csv
A,L,MU,K,ETA,ADH,STOR=1.,2.,.02,40.,24.,6.,.12
CAP=3.5*np.pi*A/2; V0=6.; H0=.45
ARMS=['closed','subthreshold','zero_head','pulse','minus','reverse','fixed_release']
LEVELS=[(4,24,.04),(8,48,.02),(16,96,.01)]
def exact_g(h):
    b=h/2;return np.pi*A**3*b**3/(4*MU*(A*A+b*b)*L)
def poisson(h,n,k):
    if h<=0:return 0
    angle=2*np.pi*np.arange(k)/k
    ring=np.c_[A*np.cos(angle),.5*h*np.sin(angle)];x=np.vstack([np.zeros((1,2))]+[ring*i/n for i in range(1,n+1)])
    ix=np.arange(k);i=ix+1;j=np.roll(i,-1);fs=[np.c_[np.zeros(k,int),i,j]]
    for lev in range(1,n):
        fs.extend([np.c_[i,j+k,j],np.c_[i,i+k,j+k]]);i=i+k;j=j+k
    tri=np.vstack(fs);p=x[tri];delta=p[:,1:]-p[:,:1];area=abs(np.linalg.det(delta))/2
    grad=np.linalg.inv(delta).transpose(0,2,1);grad=np.concatenate([-grad.sum(axis=1,keepdims=True),grad],axis=1)
    local=area[:,None,None]*(grad@grad.transpose(0,2,1))
    M=coo_matrix((local.ravel(),(np.broadcast_to(tri[:,:,None],local.shape).ravel(),np.broadcast_to(tri[:,None,:],local.shape).ravel())),shape=(len(x),len(x))).tocsc()
    rhs=np.bincount(tri.ravel(),np.repeat(area/3,3));free=len(x)-k
    vel=spsolve(M[:free,:free],rhs[:free]/(MU*L))
    return float(rhs[:free]@vel)
def loads(arm,t):
    normal=(3. if arm=='subthreshold' else 24.) if 1<=t<7 else 0.
    sign=0 if arm=='zero_head' else (-1 if arm=='minus' or (arm=='reverse' and t>=4) else 1)
    return normal,float(sign) if 1<=t<7 else 0.
def ref_h(arm,t):
    if arm=='fixed_release':return H0
    if arm in ('closed','subthreshold') or t<=1:return 0.
    h=H0*(-np.expm1(-min(t-1,6)*K/ETA))
    return h if t<=7 else max(0.,(h+ADH/K)*np.exp(-(t-7)*K/ETA)-ADH/K)
T_CLOSE=7+(ETA/K)*np.log1p(K*ref_h('pulse',7)/ADH)
def reference(arm):
    # Restart at every explicit forcing change.
    x=0.;xs=[0.];ab=0.
    for a,b in zip([0,1,4,7,T_CLOSE],[1,4,7,T_CLOSE,14]):
        drive=loads(arm,(a+b)/2)[1]
        def fun(t,y):
            q=exact_g(ref_h(arm,t))*(drive-2*STOR*y[0])
            return q,abs(q)
        z=solve_ivp(fun,[a,b],[x,ab],method='DOP853',rtol=1e-12,atol=1e-14);assert z.success
        x,ab=z.y[:,-1];xs.append(x)
    return xs[-1],ab
def simulate(arm,dt,conduct):
    h=ref_h(arm,0.);x=0.;t=np.arange(1+round(14/dt))*dt
    hs=[h];xs=[x];rates=[0.];absq=0.;work=0.;diss=0.;maxres=0.;close=None;open_t=None
    def energy(h,x):return CAP*(K*h*h/2+ADH*h)+STOR*x*x
    e0=energy(h,x)
    for a,b in zip(t[:-1],t[1:]):
        T,F=loads(arm,(a+b)/2);step=b-a
        if arm in ('closed','fixed_release'):pieces=[(step,h)]
        elif h==0 and T<=ADH:pieces=[(step,0.)]
        else:
            y=(h+(T-ADH-K*h/2)*step/ETA)/(1+K*step/(2*ETA))
            if h==0 and y>0 and open_t is None:open_t=a
            if y<=0:
                d=ETA*h/(ADH-T+K*h/2)
                pieces=[(d,0.),(step-d,0.)];close=a+d
            else:pieces=[(step,y)]
        q=0.
        for d,y in pieces:
            if d<1e-14:continue
            mid=(h+y)/2;G=conduct(mid);q=G*(F-2*STOR*x)/(1+G*STOR*d)
            dx=d*q;dh=y-h
            work+=CAP*T*dh+F*dx
            diss+=CAP*ETA*dh*dh/d+(q*dx/G if G>0 else 0.)
            absq+=abs(dx);h=y;x+=dx
            maxres=max(maxres,abs(energy(h,x)-e0-work+diss))
        hs.append(h);xs.append(x);rates.append(q)
    h=np.array(hs);x=np.array(xs);neck=CAP*h;v=np.c_[V0-x-neck/2,V0+x-neck/2]
    return dict(t=t,h=h,X=x,q=np.array(rates),V=v,neck=neck,absolute_transfer=absq,work=work,diss=diss,
      energy_err=maxres/max(1.,abs(work),abs(diss)),close=close,open_t=open_t,
      budget=max(abs(v.sum(1)+neck-2*V0))/(2*V0),
      local_budget=float(max(np.max(abs(v[:,0]+x+neck/2-V0)),np.max(abs(v[:,1]-x+neck/2-V0)))/V0))
def solid(x,z,low,high,check=True):
    # Closed oriented heightfield triangulation with consistent diagonal on shared patches.
    xx,zz=np.meshgrid(x,z,indexing='ij');N=xx.size
    lo=np.c_[xx.ravel(),low.ravel(),zz.ravel()];hi=np.c_[xx.ravel(),high.ravel(),zz.ravel()];xyz=np.vstack((lo,hi))
    v=np.arange(N).reshape(xx.shape);i,j,k,l=v[:-1,:-1].ravel(),v[1:,:-1].ravel(),v[1:,1:].ravel(),v[:-1,1:].ravel()
    shell=np.r_[np.c_[i,j,k],np.c_[i,k,l]]
    rim=np.r_[v[:,0],v[-1,1:],v[-2::-1,-1],v[0,-2:0:-1]];b=np.roll(rim,-1)
    faces=np.vstack([shell,shell[:,::-1]+N,np.c_[rim,b+N,b],np.c_[rim,rim+N,b+N]])
    if check:assert _closed_oriented(faces)
    return signed_volume_gradient(xyz,faces)[0]
def geometry(n,h,x):
    xx=np.linspace(-6,6,12*n+1);zz=np.r_[-1.5,np.sin(np.linspace(-np.pi/2,np.pi/2,4*n+1)),1.5]
    X,Z=np.meshgrid(xx,zz,indexing='ij');s=abs(X);w=np.sqrt(np.maximum(1-Z*Z,0))
    f=np.clip((2.5-s)/1.5,0,1);lens=np.where((s>1)&(s<5.5),np.sin(np.pi*(s-1)/4.5)**2,0.)
    vl,vr=V0-x-CAP*h/2,V0+x-CAP*h/2
    gap=(h*f+np.where(X<0,vl,vr)*lens/(2.25*np.pi/2))*w
    pillow=np.maximum(0,1-(Z/1.5)**2)
    top=3+(2*V0)/2/(6*2)*np.sin(np.pi*(X+6)/12)**2*pillow
    bottom=-3-(np.where(X<0,vl,vr)+CAP*h/2)/2/(3*2)*np.sin(np.pi*X/6)**2*pillow
    cells=[solid(xx,zz,gap/2,top)]
    for use in [xx<=0,xx>=0]:cells.append(solid(xx[use],zz,bottom[use],-gap[use]/2))
    # The independent polyhedral readback uses both volumes and actual dry margins.
    # Integrate fluid as a heightfield with the identical triangle rule; ignore dry coincident faces.
    fluid=solid(xx,zz,-gap/2,gap/2,False);env=solid(xx,zz,bottom,top)
    dry=bool(np.max(abs(np.r_[gap[0],gap[-1],gap[:,0],gap[:,-1]]))<1e-10)
    sep=min((top-gap/2).min(),(-gap/2-bottom).min())
    return dict(cells=cells,fluid=fluid,env=env,partition=abs(env-sum(cells)-fluid)/env,
        cell_error=max(abs(np.array(cells)/[108,54,54]-1)),fluid_error=abs(fluid/(2*V0)-1),
        boundary_dry=dry,clearance=float(sep),center_gap=float(gap[len(xx)//2].max()))
def main(S):
    import embryo.vertex_doublet as vd
    lock(S,'fixture',[Path(__file__),Path(vd.__file__)],dict(levels=LEVELS,arms=ARMS,normal_pressure=[3,24],adhesion_pressure=ADH,spring=K,drag=ETA,fluid_viscosity=MU,hydraulic_head=1,window=[1,7],units='um, Pa, s'))
    res={};gt=[];sample=[0,1,4,7,7.4,8,14]
    for n,k,dt in LEVELS:
        # Numerical cross-section conductivity correction tabulated on an independent aperture grid.
        hh=np.r_[.001,.025,np.linspace(.05,.5,10)]
        ratios=np.array([poisson(h,n,k)/exact_g(h) for h in hh]);gc=lambda y:exact_g(y)*np.interp(y,hh,ratios)
        hcheck=.37;testg=poisson(hcheck,n,k)
        gtest=dict(h=hcheck,conductance=testg,analytic=exact_g(hcheck),relative_error=abs(testg/exact_g(hcheck)-1),
                   interp_rel=abs(gc(hcheck)/testg-1),closed=poisson(0,n,k))
        gt.append(gtest)
        for arm in ARMS:
            run=simulate(arm,dt,gc);ref,ab=reference(arm)
            rr=[geometry(n,run['h'][round(s/dt)],run['X'][round(s/dt)]) for s in sample]
            ff={j:run[j] for j in ('energy_err','close','open_t','budget','local_budget','absolute_transfer','work','diss')}
            ff.update(transfer=run['X'][-1],abs_ref=ab,transfer_ref=ref,transfer_7=run['X'][round(7/dt)],
               aperture_err=np.max(abs(run['h']-np.array([ref_h(arm,t) for t in run['t']])))/H0,
               peak=run['h'].max(),min_chamber=run['V'].min(),meshes=rr)
            res[f'{arm}_{n}']=ff
            if n==16:np.savez_compressed(S/f'fixture_{arm}.npz',**{j:run[j] for j in ('t','h','X','q','V','neck')})
        print('mechanics refinement',n,'complete',flush=True)
    checks=dict(open_conductance=gt[-1]['relative_error']<.02,refinement=all(gt[i]['relative_error']>gt[i+1]['relative_error'] for i in (0,1)))
    for arm in ARMS:
        r=res[arm+'_16'];mid=res[arm+'_8']
        checks[arm+'_balance']=max(r['budget'],r['local_budget'])<1e-8 and r['min_chamber']>0 and r['energy_err']<1e-8
        checks[arm+'_wall']=r['aperture_err']<.01 and all(m['boundary_dry'] and m['clearance']>0 and m['partition']<1e-8 and m['cell_error']<.005 and m['fluid_error']<.005 for m in r['meshes'])
        if arm in ('closed','zero_head','subthreshold'):
            checks[arm+'_flow']=r['absolute_transfer']<1e-10
        else:checks[arm+'_flow']=abs(r['absolute_transfer']/mid['absolute_transfer']-1)<.02 and abs(r['absolute_transfer']/r['abs_ref']-1)<.02
        if arm in ('pulse','minus','reverse','zero_head'):
            checks[arm+'_closure']=r['close'] is not None and abs(r['close']-T_CLOSE)<.05
    checks['antisym']=abs(res['pulse_16']['transfer']+res['minus_16']['transfer'])<1e-10
    put(S/'fixture.json',dict(arms=res,conductance=gt,checks=checks,all_pass=all(checks.values()),closure_reference=T_CLOSE))
if __name__=='__main__':main(Path(sys.argv[1]))
