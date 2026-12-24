"""Matched local smoothing and map diagnostics for the unchanged material."""
import numpy as np
from scipy.ndimage import convolve1d
from . import moving_ternary_stable as moving


def prepare(u,index,dx,core=.06,outer=.12,radius=.45):
    if not 0<core<outer:raise ValueError('Ordered positive smoothing radii required')
    x,y=moving.coordinates(dx)
    if u.shape!=(4,*x.shape) or np.any(u[3]!=0):raise ValueError('Full unseeded source grid required')
    r=np.hypot(x-x[index],y-y[index]);fixed=x*x+y*y>=radius**2
    if np.any(fixed & (r<outer+2*dx)):raise ValueError('Smoothing support too near fixed exterior')
    t=np.clip((r-core)/(outer-core),0,1)
    weight=1-10*t**3+15*t**4-6*t**5
    weight[r<=core]=1;weight[r>=outer]=0
    if weight.min()<0 or weight.max()>1:raise ValueError('Invalid blending weight')
    filtered=convolve1d(convolve1d(u,[1/6,2/3,1/6],axis=1,mode='nearest'),[1/6,2/3,1/6],axis=2,mode='nearest')
    v=u.copy();support=weight>0
    v[:,support]=u[:,support]*(1-weight[support])+filtered[:,support]*weight[support]
    if not np.array_equal(v[:,fixed],u[:,fixed]):raise ValueError('Changed fixed exterior')
    return v,dict(fixed=fixed,core=(r<=core)&~fixed,shell=(r>core)&(r<outer)&~fixed,full=~fixed),weight


def maps(u,force,masks,index,floor=1e-6):
    if np.any(u[3]!=0):return dict(applicable=False)
    s=force[3]-np.sum(u[:3]*force[:3],axis=0)
    singular=np.any(u[:3]>=1,axis=0)
    valid=~singular
    growth=np.full_like(s,np.nan)
    growth[valid]=np.sum(u[:3,valid]/(1-u[:3,valid])*(force[:3,valid]-force[3,valid]),axis=0)
    regions={}
    for name in ['core','shell','full']:
        mask=masks[name];bad=singular&mask;resolved=not np.any(bad)
        regions[name]=dict(minimum_slope=float(s[mask].min()),negative_count=int(np.sum(s[mask]<-floor)),
                           growth_resolved=bool(resolved),singular_count=int(bad.sum()),
                           maximum_growth=float(growth[mask].max()) if resolved else None,
                           positive_growth_count=int(np.sum(growth[mask]>floor)) if resolved else None)
    return dict(applicable=True,site_slope=float(s[index]),site_growth=float(growth[index]) if valid[index] else None,
                site_growth_resolved=bool(valid[index]),regions=regions)


def recurrence(history,floor=1e-6):
    first=history[0]['map']
    eligible=(first['applicable'] and first['site_growth_resolved'] and first['site_slope']>=floor and first['site_growth']<=-floor)
    hits=[bool(row['map']['site_growth_resolved'] and row['map']['site_slope']<-floor and row['map']['site_growth']>floor) for row in history]
    confirmed=next((i for i in range(1,len(hits)) if hits[i-1] and hits[i]),None) if eligible else None
    return dict(initially_cleared=bool(eligible),single_crossing=any(hits[1:]),recurred=bool(confirmed is not None),
                first_time=history[confirmed-1]['time'] if confirmed is not None else None,
                confirmation_time=history[confirmed]['time'] if confirmed is not None else None)
