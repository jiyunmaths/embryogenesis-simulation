# Stage-wise geometry, timing and intermediate-cell fractions in saved regulatory runs.
import json,numpy as np
from scipy.spatial import ConvexHull
S='/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies'
P={1201:f'{S}/fresh-regulatory-pilot/h1201_control_fine',1202:f'{S}/fresh-regulatory-h1202/control/h1202_control_fine',1203:f'{S}/fresh-regulatory-h1203/control/h1203_control_fine'}
M={1202:f'{S}/fresh-regulatory-h1202/material/h1202_material_fine',1203:f'{S}/fresh-regulatory-h1203/material/h1203_material_fine'}
W={1202:f'{S}/whole-generation-formation-h1202/division/h1202_division_fine',1203:f'{S}/whole-generation-formation-h1203-memory-recovery/division/h1203_division_fine'}
def geom(r):
    c=np.array(r['centers']);v=np.array(r['volumes']);D=2*(3*v/(4*np.pi))**(1/3)
    d=np.linalg.norm(c[:,None]-c[None],axis=2);dn=d/(.5*(D[:,None]+D[None]));np.fill_diagonal(dn,np.inf);g=np.array(r['conductance'])
    n=len(c);hull=len(ConvexHull(c).vertices) if n>=5 else n
    return dict(n=n,t=r['time'],nn=np.sort(dn,axis=1)[:,0].mean(),inner=n-hull,edges=(g>0).sum()/n,near=((g>0)&(dn<1.3)).sum()/n,ax=r['axis_ratio'],D=D.mean(),bo=r.get('boundary_occupancy'),rad=np.linalg.norm(c-c.mean(0),axis=1).max())
print('space-filling (FCC) NN/D = 0.905; touching spheres = 1.0')
for h,p in P.items():
    H=json.load(open(p+'/history.json'));print('--',h,'records',len(H),'t range',H[0]['time'],H[-1]['time'],'profiles keys',list(H[-1]['profiles'].keys()))
    seen={}
    for r in H:
        n=len(r['ids'])
        if n in (2,4,8,16,32) and not r['dividing_ids'] and n not in seen:seen[n]=r
    prev=None
    first={}
    for r in H:
        n=len(r['ids']);first.setdefault(n,r['time'])
    print('  time first reaching count:',{k:round(first[k],2) for k in (2,4,8,16,32) if k in first},' 32 reached',round(first.get(32,-1),2))
    for n,r in seen.items():
        g=geom(r);print(f"  n={g['n']:2d} t={g['t']:6.2f} NN/D {g['nn']:.3f} hull-interior {g['inner']} mean edges {g['edges']:.1f} near-contact {g['near']:.1f} axis {g['ax']:.3f} D {g['D']:.3f} max radius {g['rad']:.2f} boundary_occ {g['bo']}")
    key=[k for k in H[-1]['profiles']]
    g=geom(H[-1]);print(f"  end n={g['n']} t={g['t']:.2f} NN/D {g['nn']:.3f} hull-interior {g['inner']} edges {g['edges']:.1f} near {g['near']:.1f} axis {g['ax']:.3f}")
print('\nWave arms: intermediate fraction by primary profile vs time and count (Saiz 2016: DP share of ICM 50-75% at 32-64 cells, 25-50% at 64-90, <25% at 90-120, 0-5% >120)')
for h,p in W.items():
    H=json.load(open(p+'/history.json'))
    keys=list(H[-1]['profiles'].keys());print('--',h,'keys',keys)
    k=keys[1] if len(keys)>1 else keys[0]
    for r in H[::3]+[H[-1]]:
        if r['time']<16.1:continue
        L=np.array(r['profiles'][k]);n=len(L)
        print(f"  t={r['time']:6.2f} cells {n:2d} N {int((L==1).sum()):2d} G {int((L==-1).sum()):2d} intermediate {int((L==0).sum()):2d} ({(L==0).mean():.2f}) SDlogN {r['log_N_sd']:.2f} active {len(r['dividing_ids'])}")
    g=geom(H[-1]);print(f"  endpoint n={g['n']} NN/D {g['nn']:.3f} hull-interior {g['inner']} edges {g['edges']:.1f} near {g['near']:.1f} axis {g['ax']:.3f} D {g['D']:.3f}")
    # first time each cell line is resolved
print('\nPer-cell resolution time spread, no-division 32-cell control runs')
for h,p in P.items():
    H=json.load(open(p+'/history.json'));k=list(H[-1]['profiles'].keys())
    k=k[1] if len(k)>1 else k[0]
    ad=H[-1]['addresses'];T={}
    for r in H:
        if len(r['ids'])!=32:continue
        L=np.array(r['profiles'][k])
        for a,l in zip(r['addresses'],L):
            if l!=0 and a not in T:T[a]=r['time']
    v=np.array(sorted(T.values()));print(' ',h,'resolved',len(v),'first %.2f median %.2f last %.2f spread %.2f time units (cell-cycle interval 2.0)'%(v[0],np.median(v),v[-1],v[-1]-v[0]))
